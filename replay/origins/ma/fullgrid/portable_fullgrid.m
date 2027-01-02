function out=portable_fullgrid(n,points)
%PORTABLE_FULLGRID Check the main grid curves using only the released JSON.
% Run portable_fullgrid(4), portable_fullgrid(6) or select a few resolutions
% with portable_fullgrid(4,[3 18]). Rate columns are MRT followed by ZF.
% This lightweight check needs neither an exchange folder nor Java.
if nargin<1,n=4;end
assert(isscalar(n) && ismember(n,[4 6]))
valid=3:18-3*(n-4);
if nargin<2,points=valid;end
assert(isvector(points) && ~isempty(points) && all(ismember(points,valid)))
points=points(:).';
assert(numel(points)==numel(unique(points)))
dir=fileparts(mfilename('fullpath'));
base=fullfile(fileparts(dir),'inputs');
geo=read_page(base,'geometry');
a=read_page(base,'fields-00');
b=read_page(base,'fields-25');
assert(a.first==0 && b.first==25)
raw=cat(1,complex(a.real,a.imag),complex(b.real,b.imag));
assert(isequal(size(raw),[50 10 8 7]) && all(isfinite(raw),'all'))
m=n-1;
modes={'MRT','ZF'};
means=zeros(numel(points),2);
se=means;
stat=means;
max_power=0;max_rate=0;max_stat=0;max_leak=0;
matched=0;placements=0;changes=0;
for j=1:numel(points)
    d=points(j);
    page=read_page(dir,sprintf('sets-%d-%02d',n,d));
    rates=read_page(dir,sprintf('rates-%d-%02d',n,d));
    assert(page.n==n && page.d==d && rates.n==n && rates.d==d)
    assert(page.layouts==50 && numel(page.rows)==50 && page.shapes<=page.total)
    observed=zeros(50,2);
    statistic=zeros(50,2);
    for g=1:50
        if iscell(page.rows),r=page.rows{g};else,r=page.rows(g);end
        assert(r.n==n && r.d==d && r.layout==g-1)
        assert(r.total==page.total && r.shapes==page.shapes)
        gain=reshape(geo.gain(g,1:m),1,m);
        u=reshape(geo.folded(g,1:m,:),m,2);
        noise=permute(reshape(raw(g,:,1:n,1:m),10,n,m),[2 3 1]);
        for k=1:2
            mode=modes{k};
            chosen=r.python.(mode);
            native=r.matlab.(mode);
            ref=rates.(mode).methods.grid;
            ids=chosen.chosen(:);
            changes=changes+double(~isequal(ids,native.chosen(:)));
            assert(numel(ids)==n && all(diff(ids)>0) && all(ismember(ids,0:d*d-1)))
            x=floor(ids/d);
            y=mod(ids,d);
            w=32+4*(n-4);
            squared=(32*(x-x.')).^2+(w*(y-y.')).^2;
            assert(all(squared(triu(true(n),1))>=(5*(d-1))^2))
            t=[32*x,w*y]/(10*(d-1))-1.6;
            assert(all(t>=-1.6-1e-12,'all') && all(t<=[1.6 w/10-1.6]+1e-12,'all'))
            v=exp(2i*pi*(t*u.'));
            f=objective(v,gain,k);
            statistic(g,k)=f;
            max_stat=max(max_stat,max(abs(f-[ref.stat(g),chosen.maximum,native.maximum])));
            placements=placements+1;
            [ybar,power,leak]=returns(v,gain,noise,k);
            observed(g,k)=ybar;
            max_rate=max(max_rate,abs(ybar-ref.original(g)));
            max_power=max(max_power,power);
            max_leak=max(max_leak,leak);
            matched=matched+size(noise,3);
        end
    end
    means(j,:)=mean(observed,1);
    se(j,:)=std(observed,0,1)/sqrt(50);
    stat(j,:)=mean(statistic,1);
end
assert(matched==1000*numel(points) && placements==100*numel(points))
assert(max_rate<1e-7 && max_stat<1e-8 && max_power<1e-8 && max_leak<1e-7)
out=struct('n',n,'points',points,'layouts',50,'draws',10,...
    'matched',matched,'placements',placements,'deployment_changes',changes,...
    'max_rate',max_rate,'max_stat',max_stat,'max_power',max_power,'max_leak',max_leak,...
    'modes',{modes},'original',means,'original_se',se,'stat',stat);
end


function data=read_page(root,name)
data=jsondecode(fileread(fullfile(root,[name '.json'])));
end


function total=objective(v,b,k)
[n,m]=size(v);
gram=v'*v;
if k==1
    eta=201/101^2;
    interaction=n*eta+(100/101)^2*abs(gram).^2;
    interference=(interaction.*(1-eye(m)))*b.';
    gain=b(:);
    ratio=gain.^2*(n^2+n*eta)./(n*sum(b)+gain.*interference);
else
    adjusted=(eye(m)+(100/n)*gram)/101;
    R=chol(adjusted);
    penalty=sum(abs(R\eye(m)).^2,2);
    ratio=b.'./(m*penalty);
end
total=sum(log2(1+ratio));
assert(isfinite(total) && total>0)
end


function [value,err,leak]=returns(v,b,z,k)
m=numel(b);
err=0;leak=0;
rate=zeros(1,size(z,3));
for l=1:size(z,3)
    H=(v.*sqrt(100*b)+z(:,:,l))/sqrt(101);
    if k==1
        W=H/norm(H,'fro');
    else
        [Q,R]=qr(H,0);
        W=Q/R';
        W=W./(sqrt(m)*vecnorm(W,2,1));
    end
    Y=H'*W;
    diagonal=diag(Y);
    Y(1:m+1:end)=0;
    if k==2,leak=max(leak,max(abs(Y),[],'all'));end
    err=max(err,abs(norm(W,'fro')^2-1));
    rate(l)=sum(log2(1+abs(diagonal).^2./(1+sum(abs(Y).^2,2))));
end
value=mean(rate);
assert(isfinite(value) && value>0)
end
