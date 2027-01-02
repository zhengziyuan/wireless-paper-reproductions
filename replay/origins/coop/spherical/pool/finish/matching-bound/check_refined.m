function report=check_refined(helper)
%CHECK_REFINED Independent replay of all extra MR-TTS signs and reciprocal cells.
%  Run check_refined with no arguments. check_matching supplies local physical
%  and matrix routines, with the original control files unchanged.
if nargin==0, report=check_matching('refined'); return; end
here=fileparts(mfilename('fullpath'));
saved=path;
cleanup=onCleanup(@()path(saved)); %#ok<NASGU>
addpath(fileparts(fileparts(fileparts(here))),'-begin')
files=dir(fullfile(here,'refinements','proof-*.json'));
rows=readtable(fullfile(here,'signs.csv'),'VariableNamingRule','preserve');
names=rows.('case');
values=nan(120,9);
for f=1:numel(files)
    data=jsondecode(fileread(fullfile(files(f).folder,files(f).name)));
    for t=1:numel(data)
        if iscell(data), tag=data{t}; else, tag=data(t); end
        p=find(strcmp(names,tag.id));
        assert(isscalar(p) && isnan(values(p,1)))
        a=helper.model(check_exact('physical',tag.id),true);
        [value,power,gt,rate]=physical(a,tag.search);
        error=max(abs([value-tag.search.lower,value-rows.signed(p)]));
        deviation=0;
        leaves=0;
        check=0;
        if a.j==1
            [new,leaves]=single_price(a,tag.cell.price_regions,helper);
            deviation=new/tag.cell.upper-1;
            check=1;
        elseif strcmp(tag.id,'M046')
            [v,high]=helper.region(a);
            cost=helper.columns(a,v,high);
            r=tag.extra;
            r.initial=[ones(1,6)*(2^32-1) ones(1,6)/6 ones(1,4)/4];
            [new,~,leaves]=helper.enclose(cost,v,r);
            deviation=new/r.upper-1;
            check=1;
        end
        if check, assert(value<=new && abs(deviation)<2e-7,'Price mismatch for %s',tag.id); end
        assert(value<=rows.upper(p) && max(error,abs(rate-rows.signed_rate(p)))<2e-8)
        values(p,:)=[a.j value power gt error rate-rows.signed_rate(p) deviation leaves check];
    end
end
assert(all(isfinite(values),'all') && min(values(:,3:4),[],'all')>0)
assert(nnz(values(:,1)==1)==96 && nnz(values(:,1)==3)==24 && sum(values(:,9))==97)
z=values(values(:,9)>0,7);
report=struct('controls',size(values,1),'price_checks',numel(z),'leaves',sum(values(:,8)),...
    'max_abs_lower_error',max(values(:,5)),'max_abs_rate_error',max(abs(values(:,6))),...
    'min_sat_margin_W',min(values(:,3)),'min_gt_margin',min(values(:,4)),...
    'min_upper_relative_change',min(z),'max_upper_relative_change',max(z),...
    'num_above_padded_upper',nnz(z>0));
end


function [value,watts,gt,rate]=physical(a,r)
p=.9999999*reshape(r.powers,a.j,6);
x=[ones(1,6);exp(1i*r.angles.')/sqrt(a.m)];
assert(min(p(:))>=0 && max(abs(abs(x(2:end,:))*sqrt(a.m)-1),[],'all')<1e-10)
useful=zeros(1,6);
d=zeros(1,6);
w=zeros(1,a.j);
gt=0;
for i=1:6
    d(i)=real(x(:,i)'*a.geo(:,:,i)*x(:,i));
end
for j=1:a.j
    for i=1:6
        m=a.H(:,:,i,j)*x(:,i);
        Q(:,:,i)=m*m'+a.C(:,:,i,j);
    end
    for k=1:6
        q=real(trace(Q(:,:,k)));
        useful(k)=useful(k)+p(j,k)*q^2;
        w(j)=w(j)+p(j,k)*q;
        gt=gt+p(j,k)*real(trace(a.psi(:,:,j)*Q(:,:,k)));
        for i=1:6
            if i==k
                c=real(x(:,k)'*a.T(:,:,k,j)*x(:,k));
            else
                c=real(trace(Q(:,:,k)*Q(:,:,i)));
            end
            d(i)=d(i)+p(j,k)*c;
        end
    end
end
value=min(useful./d);
rate=sum(log2(1+useful./d));
watts=a.s.power-max(w);
gt=a.s.limit-gt;
end

function [y,f]=noise_rows(a,k,H)
Q=a.Q(:,:,k,1);
E=a.e;
G=a.geo(:,:,k);
qmin=-H.support(-Q,E,1);
qmax=H.support(Q,E,1);
assert(qmin>0 && qmax>qmin)
h=H.support(Q,G,a.eta0(k));
w=.5-.5*cos(pi*(0:128)'/128);
y=(1-w)/qmax+w/qmin;
lines=[a.eta0(k)*y,ones(size(y))/h];
slopes=[-logspace(log10(.0125),log10(5),12) logspace(log10(.006),log10(.95),12)]/h;
for slope=slopes
    lines(:,end+1)=slope-y*H.support(slope*Q-G,E,1); %#ok<AGROW>
end
[~,id]=max(lines(1:end-1,:)+lines(2:end,:),[],2);
f=inf(129,1);
for t=1:128
    f(t:t+1)=min(f(t:t+1),lines(t:t+1,id(t)));
end
assert(min(f)>0 && all(isfinite(f)))
end


function [upper,n]=single_price(a,packet,H)
if isvector(packet), packet=packet(:).'; end
n=size(packet,1);
assert(size(packet,2)==18 && n>=1 && n<=256)
left=packet(:,1:2:12); right=packet(:,2:2:12);
assert(all(left>=0 & right<=128 & left<right & left==fix(left) & right==fix(right),'all'))
assert(sum(prod(right-left,2))==128^6)
for t=2:n
    overlap=(right(t,:)>left(1:t-1,:)) & (left(t,:)<right(1:t-1,:));
    assert(~any(all(overlap,2)))
end
y=zeros(129,6);
f=zeros(129,6);
for i=1:6
    [y(:,i),f(:,i)]=noise_rows(a,i,H);
end
W=cell(6);
for k=1:6
    M=a.H(:,:,k,1);
    u=M(:,1)/norm(M(:,1));
    C=a.C(:,:,k,1);
    z=y(:,k);
    G=H.cost_of(a,1,k,a.psi(:,:,1),z,-1)/a.s.limit;
    assert(min(G)>0)
    m=2*real(u'*C*u)+4*(a.n+1)*a.rv*a.av(k,1);
    V=H.affine(a,1,k,a.T(:,:,k,1),m,z,-1);
    % Midpoint difference of the chord and the product of affine functions.
    raw=z.*V+G.*f(:,k);
    mid=@(w) .5*(w(1:end-1)+w(2:end));
    delta=max(0,mid(raw)-mid(z).*mid(V)-mid(G).*mid(f(:,k)));
    W{k,k}=raw-max([0;delta],[delta;0]);
    for i=1:6
        if k==i, continue; end
        P=a.H(:,:,i,1);
        p=P(:,1)/norm(P(:,1));
        F=P(:,2:end)-p*(p'*P(:,2:end));
        E=F*F';
        A=a.C(:,:,i,1);
        lost=real(trace(E)+trace(A));
        body=H.cost_of(a,1,k,p*p',z,-1);
        scatter=H.cost_of(a,1,k,A,z,-1);
        err=H.cost_of(a,1,k,E,z,1);
        theta=sqrt(max(err)/max(1e-30,min(body)*(a.qmax(i,1)-lost)));
        theta=max(1e-5,min(1,theta));
        c=(1-theta)*body;
        d=scatter-c*lost-(1/theta-1)*err;
        W{k,i}=c+d*y(:,i).'+G*f(:,i).';
    end
end
upper=0;
for t=1:n
    lambda=packet(t,13:18);
    assert(min(lambda)>0 && abs(sum(lambda)-1)<1e-9)
    for k=1:6
        idx=left(t,k)+1:right(t,k)+1;
        den=lambda(k)*W{k,k}(idx);
        for i=1:6
            if k==i, continue; end
            jj=left(t,i)+1:right(t,i)+1;
            den=den+lambda(i)*min(W{k,i}(idx,jj),[],2);
        end
        assert(iscolumn(den) && min(den)>0)
        upper=max(upper,lambda(k)/min(den));
    end
end
end
