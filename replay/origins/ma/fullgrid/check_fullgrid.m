function result=check_fullgrid(n,exchange,points,proof)
%CHECK_FULLGRID Verify exact MATLAB winners and physical returns.
% Run fullgrid_rates.py --export checks first, then for example
% check_fullgrid(4,'checks',[0 3 18]). Zero selects the four controls.
if nargin<1,n=4;end
if nargin<2,exchange='checks';end
if nargin<3||isempty(points),points=[0 3:18-3*(n-4)];end
assert(ismember(n,[4 6]) && ~isempty(points))
assert(all(ismember(points,[0 3:18-3*(n-4)])) && numel(unique(points))==numel(points))
if ~iscell(exchange),exchange={exchange exchange};end
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
if nargin<4
    proof=fullfile(fileparts(fileparts(root)),'strict','validation','two-timescale-ma-20261229','sets');
end
addpath(proof,'-begin')
assert(isfile(fullfile(proof,'exact_grid.m')))
geometry=data(root,'inputs','geometry');
x=data(root,'inputs','fields-00');
y=data(root,'inputs','fields-25');
assert(x.first==0 && y.first==25)
raw=cat(1,complex(x.real,x.imag),complex(y.real,y.imag));
assert(isequal(size(raw),[50 10 8 7]))
waves=complex(zeros(50,1010,n,n-1));
waves(:,1:10,:,:)=raw(:,:,1:n,1:n-1);
for j=0:10:40
    field=load(fullfile(exchange{1},sprintf('fresh-%02d.mat',j)));
    assert(field.first==j && isequal(size(field.fields),[10 1000 6 5]))
    waves(j+1:j+10,11:1010,:,:)=field.fields(:,:,1:n,1:n-1);
end
assert(all(isfinite(waves),'all'))
prior=data(root,'grid',sprintf('n%d',n));
historical=data(root,'grid','continuous');
base=historical.(sprintf('x%d',n));
ordered=data(root,'grid',sprintf('finite-%d',n));
checks=cell(1,numel(points));
for j=1:numel(points)
    d=points(j);
    log=data(folder,'',sprintf('rates-%d-%02d',n,d));
    actual=load(fullfile(exchange{2},sprintf('rates-%d-%02d.mat',n,d)));
    if d~=0
        page=data(folder,'',sprintf('sets-%d-%02d',n,d));
        assert(page.n==n && page.d==d && numel(page.rows)==50)
    else
        page=[];
    end
    checks{j}=point(n,d,geometry,waves,prior,base,ordered,page,log,actual);
end
result=struct('n',n,'points',points,'checks',{checks});
if any(points~=0)
    result.portable=portable_fullgrid(n,points(points~=0));
end
end


function r=data(root,sub,name)
r=jsondecode(fileread(fullfile(root,sub,[name '.json'])));
end


function x=pick(a,i)
if iscell(a),x=a{i};else,x=a(i);end
end


function out=point(n,d,geo,waves,prior,base,ordered,page,log,actual)
assert(log.n==n && log.d==d)
m=n-1;
max_power=0;max_leak=0;max_rate=0;max_stat=0;
trials=0;ratios=0;witnesses=0;strict=0;checks=0;
for i=1:50
    u=reshape(geo.folded(i,1:m,:),m,2);
    b=reshape(geo.gain(i,1:m),1,m);
    noise=permute(reshape(waves(i,:,:,:),1010,n,m),[2 3 1]);
    if d
        P=grid_fields(geo,n,d,i-1);
        r=pick(page.rows,i);
        assert(r.layout==i-1 && r.n==n && r.d==d && r.total==page.total && r.shapes==page.shapes)
    end
    for s={'MRT','ZF'}
        mode=s{1};
        target=log.(mode).methods;
        if d
            native=r.matlab.(mode);
            list=expand(native.groups,n,d);
            assert(size(list,1)==native.finalists)
            assert(ismember(native.chosen(:).',list,'rows'))
            [winner,ties,decimal]=exact_grid(P,list+1,mode);
            assert(isequal(winner(:)-1,native.strict(:)) && ties==native.exact_ties)
            assert(strcmp(ratio_digest(decimal),native.product))
            ratios=ratios+size(list,1);
            strict=strict+1;
            previous=pick(prior.(mode).rows,d-2);
            assert(previous.D==d)
            ordered_index=reshape(previous.index(i,:),1,n);
            e=struct('grid',r.python.(mode).chosen(:).','frozen',r.python.(mode).strict(:).',...
                     'native',native.chosen(:).','frozen_native',native.strict(:).',...
                     'prior',ordered_index,'sorted_prior',sort(ordered_index),...
                     'reversed',flip(r.python.(mode).chosen(:).'));
            if d==3
                z=pick(ordered.layouts,i);
                e.permuted=z.(mode).index(2,:);
                e.oracle=z.(mode).index(3,:);
            end
            p=struct();
            for item=fieldnames(e).'
                tag=item{1};
                ids=e.(tag);
                assert(all(ismember(ids,0:d*d-1)) && numel(unique(ids))==n)
                p.(tag)=P.grid(ids+1,:);
            end
            if d<=4
                assert(abs(previous.objective(i)-native.maximum)<1e-8)
            end
        else
            initial=[mod((0:n-1)',n/2)-(n/2-1)/2,floor((0:n-1)'/(n/2))-.5];
            p=struct('fixed',initial*.5,'wide',initial*1.6,...
                     'source',reshape(base.(mode).positions(i,:,:),n,2),...
                     'refined',reshape(prior.(mode).continuous(i,:,:),n,2));
        end
        for item=fieldnames(p).'
            tag=item{1};
            coord=p.(tag);
            t=target.(tag);
            assert(all(abs(coord(:,1))<=1.6+1e-8))
            assert(all(abs(coord(:,2)-(n-4)/5)<=1.6+(n-4)/5+1e-8))
            for j=1:n-1
                assert(min(sum((coord(j+1:end,:)-coord(j,:)).^2,2))>=.25-1e-8)
            end
            V=exp(2i*pi*(coord*u.'));
            estimated=statistic(V,b,mode);
            max_stat=max(max_stat,abs(estimated-t.stat(i)));
            checks=checks+1;
            if d && ismember(tag,{'grid','native','frozen','frozen_native'})
                assert(abs(estimated-native.maximum)<1e-8)
            end
            k=[mode '_' tag];
            if isfield(actual,k) || (d==3 && ismember(tag,{'permuted','oracle'}))
                [rate,power,leak]=receiver(V,b,noise,mode);
                err=max(abs([mean(rate(1:10))-t.original(i),mean(rate(11:end))-t.fresh(i)]));
                if isfield(actual,k)
                    a=actual.(k);
                    err=max(err,max(abs(rate-a(i,:))));
                    witnesses=witnesses+numel(rate);
                end
                max_rate=max(max_rate,err);
                max_power=max(max_power,power);
                max_leak=max(max_leak,leak);
                trials=trials+numel(rate);
            end
        end
    end
end
assert(strict==100*(d~=0) && witnesses==101000*(1+3*(d==0)))
assert(max_power<1e-8 && max_leak<1e-7 && max_rate<1e-7 && max_stat<1e-8)
out=struct('n',n,'d',d,'ratios',ratios,'exact',strict,'matched',witnesses,...
    'evaluated',trials,'objectives',checks,'max_power',max_power,'max_leak',max_leak,...
    'max_rate',max_rate,'max_stat',max_stat);
end


function list=expand(canonical,n,d)
% Integer translations and central inversion only. Every tuple is unordered.
if numel(canonical)==n,canonical=reshape(canonical,1,n);end
assert(size(canonical,2)==n && all(diff(canonical,1,2)>0,'all'))
list=zeros(0,n);
for j=1:size(canonical,1)
    x=canonical(j,:);
    assert(x(1)<d && min(mod(x,d))==0)
    a=floor(x(end)/d);
    b=max(mod(x,d));
    other=d*a+b-fliplr(x);
    dx=(0:d-a-1)'*d;
    offsets=dx+(0:d-b-1);
    list=[list;offsets(:)+x]; %#ok<AGROW>
    if ~isequal(other,x)
        list=[list;offsets(:)+other]; %#ok<AGROW>
    end
end
list=sortrows(list);
assert(isequal(unique(list,'rows'),list))
X=floor(list/d);
Y=mod(list,d);
for j=1:n-1
    dx=32*(X(:,j+1:end)-X(:,j));
    dy=(32+4*(n-4))*(Y(:,j+1:end)-Y(:,j));
    assert(all(dx.^2+dy.^2>=(5*(d-1))^2,'all'))
end
end


function label=ratio_digest(pair)
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(int8([pair{1} '/' pair{2}]));
label=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end


function value=statistic(V,b,mode)
% The ZF test uses one Schur complement per receiver.
[n,m]=size(V);
value=0;
G=V'*V;
for j=1:m
    k=[1:j-1 j+1:m];
    if strcmp(mode,'MRT')
        term=201*n+1e4*abs(G(j,k)).^2;
        ratio=b(j)^2*(n*n+n*201/101^2)/(n*sum(b)+b(j)*sum(term.*b(k))/101^2);
    else
        A=(eye(m)+100/n*G)/101;
        q=A(j,j)-A(j,k)*(A(k,k)\A(k,j));
        ratio=real(q)*b(j)/m;
    end
    value=value+log2(1+ratio);
end
end


function [rate,error,leak]=receiver(V,b,sc,mode)
m=numel(b);
H=(V.*(10*sqrt(b))+sc)/sqrt(101);
if strcmp(mode,'MRT')
    W=H./sqrt(sum(abs(H).^2,[1,2]));
else
    W=complex(zeros(size(H)));
    for j=1:size(H,3)
        A=H(:,:,j);
        Q=A/(A'*A);
        W(:,:,j)=Q./sqrt(m*sum(abs(Q).^2,1));
    end
end
error=max(abs(sum(abs(W).^2,[1,2])-1),[],'all');
Y=abs(pagemtimes(H,'ctranspose',W,'none'));
leak=0;
if strcmp(mode,'ZF')
    leak=max(Y.*(1-eye(m)),[],'all');
end
signal=sum((Y.^2).*eye(m),2);
interference=sum((Y.^2).*(1-eye(m)),2);
rate=reshape(sum(log2(1+signal./(1+interference)),1),1,[]);
assert(isreal(rate) && min(rate)>0 && max(rate)<1000)
end
