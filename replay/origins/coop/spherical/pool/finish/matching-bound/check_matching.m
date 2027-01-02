function summary=check_matching(selection)
%CHECK_MATCHING Price every selected MR region in an independently built link.
%  check_matching              five examples including M045 and S088
%  check_matching('refined')    all common-sign searches and additional bounds
%  check_matching('all')       all 336 matched controls
%  check_matching([lo hi])     zero-based half-open range of certificate IDs
%
%  Uses only base MATLAB and the public check_exact / six_links geometry.
%  The Python branch search is not run here. Rebuild the matrices from the
%  geometry, recompute their supports and check the stored price vector on
%  each region, plus each strictly backed-off achievable SINR.
if nargin==0, selection='short'; end
if ~isnumeric(selection) && strcmp(selection,'refined')
    helper=struct('model',@model,'region',@region,'columns',@columns,'enclose',@enclose,...
        'affine',@affine,'cost_of',@cost_of,'support',@support);
    summary=check_refined(helper);
    return
end
if isnumeric(selection)
    assert(numel(selection)==2 && 0<=selection(1) && selection(1)<selection(2) && ...
        selection(2)<=336 && all(selection==fix(selection)))
    ids=selection(1):selection(2)-1;
elseif strcmp(selection,'all')
    ids=0:335;
else
    assert(strcmp(selection,'short'))
    ids=[90 91 120 240 328];
end
here=fileparts(mfilename('fullpath'));
final=fileparts(here);
pool=fileparts(final);
saved=path;
guard=onCleanup(@()path(saved)); %#ok<NASGU>
addpath(fileparts(pool),'-begin')
old=solutions(pool,final);
files=dir(fullfile(here,'certificates','price-*.json'));
stats=nan(numel(ids),8);
for z=1:numel(files)
    packet=jsondecode(fileread(fullfile(files(z).folder,files(z).name)));
    for a=1:numel(packet)
        if iscell(packet), r=packet{a}; else, r=packet(a); end
        h=find(ids==r.id);
        if isempty(h), continue; end
        assert(isnan(stats(h,1)))
        fast=strcmp(r.method,'MR-TTS-TS');
        if r.id>=240
            key=sprintf('S%03d',r.id-240);
            assert(fast)
        else
            key=sprintf('M%03d',floor(r.id/2));
            assert(fast==(mod(r.id,2)==0))
        end
        assert(strcmp(case_key(r),key))
        physical=check_exact('physical',key);
        method=strrep(r.method,'-','_');
        endpoint=old.(key).(method);
        data=model(physical,fast);
        [vertices,high]=region(data);
        cost=columns(data,vertices,high);
        [price,root,count]=enclose(cost,vertices,r);
        [low,w,gt,error]=replay(data,endpoint);
        deviation=(price-r.upper)/r.upper;
        stats(h,:)=[low,price,count,deviation,abs(root/r.root-1),w,gt,error];
        assert(all(isfinite(stats(h,:))) && low>0 && w>0 && gt>0)
        assert(price>=low && deviation<2e-7 && abs(root/r.root-1)<2e-7 && error<2e-8,...
            'Reconstruction check failed at %s %s',key,method)
    end
end
assert(all(isfinite(stats),'all'))
table=readtable(fullfile(here,'bounds.csv'),'VariableNamingRule','preserve');
assert(isequal(table.id(:),(0:335)'))
delta=abs(table.lower(ids+1)-stats(:,1));
assert(max(delta)<2e-8)
summary=struct('first',ids(1),'last',ids(end),'count',numel(ids),'leaves',sum(stats(:,3)),...
    'max_abs_lower_error',max(delta),'max_abs_user_error',max(stats(:,8)),...
    'min_sat_margin_W',min(stats(:,6)),'min_gt_margin',min(stats(:,7)),...
    'min_upper_relative_change',min(stats(:,4)),'max_upper_relative_change',max(stats(:,4)),...
    'max_abs_root_relative_error',max(stats(:,5)),'num_above_padded_upper',nnz(stats(:,4)>0));
end

function old=solutions(pool,final)
old=struct();
files=[dir(fullfile(pool,'states','multi-*.json'));dir(fullfile(pool,'states','single-*.json'))];
for p=1:numel(files)
    f=files(p);
    rows=jsondecode(fileread(fullfile(f.folder,f.name)));
    for h=1:numel(rows)
        if iscell(rows), x=rows{h}; else, x=rows(h); end
        if x.settings.single==0, k='M'; else, k='S'; end
        key=sprintf('%s%03d',k,x.id);
        assert(~isfield(old,key))
        old.(key)=x.methods;
    end
end
assert(numel(fieldnames(old))==216)
files=dir(fullfile(final,'states','angles-*.json'));
for p=1:numel(files)
    f=files(p);
    rows=jsondecode(fileread(fullfile(f.folder,f.name)));
    for h=1:numel(rows)
        if iscell(rows), x=rows{h}; else, x=rows(h); end
        if ~startsWith(x.method,'MR-'), continue; end
        name=strrep(x.method,'-','_');
        old.(case_key(x)).(name)=x.methods.(name);
    end
end
end

function value=case_key(row)
key=matlab.lang.makeValidName('case');
if isfield(row,'case'), key='case'; end
value=row.(key);
end

function a=model(physical,fast)
s=physical.s;
L=physical.L;
k=10^(s.leo_db/10);
b=10^(s.ground_db/10);
rv=.004/(1+b);
[N,J]=size(L.T);
m=s.cells;
e=zeros(1+m); e(1,1)=1;
a=struct('s',s,'fast',fast,'j',J,'m',m,'n',N,'rv',rv,'e',e);
r=sqrt(b*rv)*L.r;
g0=sqrt(1000/1001*L.gn).*L.gd;
g1=sqrt(1000/1001*L.gr_gain).*L.gr;
g=g1.*r;
v=1+L.gn/1001+L.gr_gain/1001.*(sum(abs(r).^2,2)+m*rv)+rv*sum(abs(g1).^2,2);
a.eta0=v+max(0,abs(g0)-sum(abs(g),2)).^2;
a.eta1=v+(abs(g0)+sum(abs(g),2)).^2;
for i=1:6
    geo=[g0(i) sqrt(m)*g(i,:)];
    a.geo(:,:,i)=geo'*geo+v(i)*e;
end
for j=1:J
    t=sqrt(k*L.ng(j)/(1+k))*L.T(:,j);
    a.psi(:,:,j)=t*t'+L.ng(j)/(1+k)*eye(N);
    for i=1:6
        dv=L.nn(j,i)/(1+k);
        av=L.nr(j,i)/(1+k);
        U=sqrt(k*av)*L.U(:,:,i,j);
        d=sqrt(k*dv)*L.d(:,i,j);
        H=[d sqrt(m)*(U.*r(i,:))];
        B=rv*(U*U');
        r2=sum(abs(r(i,:)).^2);
        C=B+(dv+av*(r2+m*rv))*eye(N);
        T=H'*C*H;
        if fast
            via=H;
            via(:,1)=0;
            varf=av^2*rv*(2*r2+m*rv);
            corr=av*rv*(real(trace(B))*e+via'*H+H'*via);
            T=2*T+norm(C,'fro')^2*e+2*(N+1)*corr+N*(N+1)*varf*e;
        end
        a.H(:,:,i,j)=H;
        a.C(:,:,i,j)=C;
        a.av(i,j)=av;
        Q=H'*H+fast*real(trace(C))*e;
        a.T(:,:,i,j)=(T+T')/2;
        a.Q(:,:,i,j)=(Q+Q')/2;
        a.qmin(i,j)=-ceiling(-Q);
        a.qmax(i,j)=ceiling(Q);
        assert(a.qmax(i,j)>a.qmin(i,j) && a.qmin(i,j)>0)
    end
end
end

function [lower,margin,gt,error]=replay(a,r)
p=reshape(r.coeff,a.j,6);
v=[ones(1,6);exp(1i*r.angles.')/sqrt(a.m)];
signal=zeros(1,6);
den=zeros(1,6);
noise=zeros(1,6);
power=zeros(1,a.j);
interference=0;
assert(min(p(:))>=0)
for j=1:a.j
    for i=1:6
        h=a.H(:,:,i,j)*v(:,i);
        outer=h*h';
        q(:,:,i)=outer+a.C(:,:,i,j);
        stream(:,:,i)=outer+a.fast*a.C(:,:,i,j);
        noise(i)=real(v(:,i)'*a.geo(:,:,i)*v(:,i));
    end
    for k=1:6
        T=stream(:,:,k);
        signal(k)=signal(k)+p(j,k)*real(trace(T))^2;
        power(j)=power(j)+p(j,k)*real(trace(T));
        interference=interference+p(j,k)*real(trace(T*a.psi(:,:,j)));
        for i=1:6
            if i==k
                cost=real(v(:,i)'*a.T(:,:,i,j)*v(:,i));
            else
                cost=real(trace(q(:,:,i)*T));
            end
            den(i)=den(i)+p(j,k)*cost;
        end
    end
end
error=max(abs(signal./(noise+den)-r.sinr(:).'));
alpha=.9999999;
lower=min(alpha*signal./(noise+alpha*den));
margin=a.s.power-alpha*max(power);
gt=a.s.limit-alpha*interference;
end

function [bound,x]=ceiling(A)
% Independent bisection of the multiplier, with a matrix check afterwards.
A=(A+A')/2;
b=A(2:end,1);
[U,d]=eig(A(2:end,2:end),'vector');
d=real(d);
z=U'*b;
a=real(A(1,1));
[peak,id]=max(d);
scale=max([abs(a) norm(z) max(abs(d)) 1e-24]);
pad=scale*2e-12;
left=max(peak,0)+pad;
right=left;
if norm(z./(left-d))>1
    right=left+norm(z);
    for r=1:44
        middle=(left+right)/2;
        if norm(z./(middle-d))>1, left=middle; else, right=middle; end
    end
end
beta=z./(right-d);
bound=a+right+real(z'*beta)+5*pad;
D=diag([bound-right;repmat(right,numel(d),1)])-A;
[~,flag]=chol(D+pad*eye(size(D)));
assert(flag==0 && isfinite(bound))
if nargout>1
    len=norm(beta);
    if len>1
        beta=beta/len;
    elseif peak>0 && len<1-1e-9
        beta(id)=exp(1i*angle(beta(id)))*sqrt(max(0,1-len^2+abs(beta(id))^2));
    end
    x=[1;U*beta];
end
end

function result=quotient(A,B,floor)
level=real(A(1,1)/B(1,1));
result=inf;
for h=1:10
    [cost,x]=ceiling(A-level*B);
    result=min(result,level+max(0,cost)/floor);
    next=real(x'*A*x)/real(x'*B*x);
    if result-next < 1e-9*max(1e-6,abs(next)), break; end
    level=next;
end
end

function price=support(A,B,floor)
m=size(A,1)-1;
K=A-real(A(1,1)/B(1,1))*B;
u=exp(1i*angle(K(2:end,1)));
for r=1:9
    x=[1;u/sqrt(m)];
    level=real(x'*A*x)/real(x'*B*x);
    K=A-level*B;
    y=K(2:end,:)*x;
    u=exp(1i*angle(y-diag(K(2:end,2:end)).*x(2:end)));
end
w=m*real(y.*conj(x(2:end)));
F=K+diag([mean(w);-w]);
price=min(quotient(A,B,1),level+max(0,ceiling(F))/floor);
end

function [points,high]=region(a)
high=zeros(a.j,6);
low=zeros(a.j,6);
for i=1:6
    for j=1:a.j
        A=a.Q(:,:,i,j);
        low(j,i)=-support(-A,a.geo(:,:,i),a.eta0(i));
        high(j,i)=support(A,a.geo(:,:,i),a.eta0(i));
    end
end
if a.j==1
    points=reshape([low;high],2,1,6);
    return
end
angles=(0:15)'*(pi/8);
axes=[cos(angles) sin(angles)];
axes(abs(axes)<1e-13)=0;
points=zeros(32,3,6);
for i=1:6
    normals=axes./high([1 3],i)';
    s=zeros(16,1);
    for t=1:16
        A=normals(t,1)*a.Q(:,:,i,1)+normals(t,2)*a.Q(:,:,i,3);
        s(t)=support(A,a.geo(:,:,i),a.eta0(i));
    end
    for t=1:16
        u=[mod(t-2,16)+1 t];
        v=normals(u,:)\s(u);
        points(2*t-1,:,i)=[v(1) low(2,i) v(2)];
        points(2*t,:,i)=[v(1) high(2,i) v(2)];
    end
end
assert(min(points(:))>0)
end

function [y,floor]=breaks(a,j,k,high)
% Check all pair intersections, including the inactive ones. Additional
% interior points cannot omit a true change of the active supporting line.
s=[0;a.eta0(k)]; b=[1/high;0];
for r=[-.8 -.15 .08 .33]
    t=r/high;
    s(end+1,1)=-ceiling(t*a.Q(:,:,k,j)-a.geo(:,:,k)); %#ok<AGROW>
    b(end+1,1)=t; %#ok<AGROW>
end
lo=1/a.qmax(k,j); hi=1/a.qmin(k,j);
y=ones(17,1)*lo; y(2)=hi; id=2;
for r=1:6
    for z=1:r-1
        id=id+1;
        if s(z)~=s(r)
            y(id)=max(lo,min(hi,(b(z)-b(r))/(s(r)-s(z))));
        end
    end
end
floor=max(y*s'+b',[],2);
end

function result=affine(a,j,k,A,price,y,side)
q=a.Q(:,:,k,j);
if a.fast
    variable=price+side*y*ceiling(side*(A-price*q));
    if min(variable)>=0 || side>0
        result=max(0,variable);
        return
    end
end
result=ones(size(y))*max(0,side*quotient(side*A,q,a.qmin(k,j)));
end

function result=cost_of(a,j,k,A,y,side)
H=a.H(:,:,k,j);
axis=H(:,1)/norm(H(:,1));
form=H'*A*H+a.fast*real(trace(a.C(:,:,k,j)*A))*a.e;
result=affine(a,j,k,form,real(axis'*A*axis),y,side);
end

function out=columns(a,vertices,high)
m=1+16*a.fast;
n=m*a.j*6;
out=struct('j',zeros(n,1),'k',zeros(n,1),'scale',ones(n,1),'plus',zeros(n,1),...
    'c',zeros(n,6),'d',zeros(n,6),'R',zeros(n,1+a.j));
for j=1:a.j
    for k=1:6
        u=(6*(j-1)+k-1)*m+(1:m);
        out.j(u)=j; out.k(u)=k;
        H=a.H(:,:,k,j);
        axis=H(:,1)/norm(H(:,1));
        C=a.C(:,:,k,j);
        y=0;
        if a.fast
            [y,floor]=breaks(a,j,k,high(j,k));
            D=min(1/max(floor),3*real(trace(C))/a.eta0(k));
            out.scale(u)=max(0,1-D*floor);
            out.plus(u)=D;
        end
        out.R(u,1)=cost_of(a,j,k,a.psi(:,:,j),y,-1)/a.s.limit;
        out.R(u,j+1)=1/a.s.power;
        slope=2*real(axis'*C*axis)+4*(a.n+1)*a.rv*a.av(k,j);
        out.d(u,k)=affine(a,j,k,a.T(:,:,k,j),slope,y,-1)/a.eta1(k);
        for i=1:6
            if k==i, continue; end
            P=a.H(:,:,i,j);
            p=P(:,1)/norm(P(:,1));
            F=P(:,2:end)-p*(p'*P(:,2:end));
            E=F*F';
            A=a.C(:,:,i,j);
            h0=real(trace(E))+a.fast*real(trace(A));
            w=cost_of(a,j,k,p*p',y,-1);
            v=cost_of(a,j,k,A,y,-1);
            e=cost_of(a,j,k,E,y,1);
            theta=sqrt(max(e)/max(1e-30,min(w)*(a.qmax(i,j)-h0)));
            theta=min(1,max(1e-5,theta));
            c=(1-theta)*w;
            bias=v-c*h0-(1/theta-1)*e;
            d=min(bias/a.eta0(i),bias/a.eta1(i));
            base=v/a.eta1(i);
            small=c*min(vertices(:,j,i))+d;
            t=small<0;
            if any(t)
                mix=.999*min(base(t)./(base(t)-small(t)));
                c=mix*c;
                d=mix*d+(1-mix)*base;
            end
            out.c(u,i)=c;
            out.d(u,i)=d;
        end
    end
end
out.index=sub2ind([a.j 6],out.j,out.k);
end

function [result,initial,n]=enclose(cost,vertices,r)
leaves=r.leaves;
if isvector(leaves), leaves=leaves(:).'; end
n=size(leaves,1);
m=size(vertices,1);
assert(all(r.initial(1:6)==2^m-1))
prices=[r.initial(:).';leaves];
masks=prices(:,1:6);
assert(all(masks>0 & masks<2^m & masks==fix(masks),'all'))
volume=ones(n,1);
overlap=true(n,n);
high=cell(1,6); low=cell(1,6);
for i=1:6
    b=uint32(masks(2:end,i));
    overlap=overlap & (bitand(repmat(b,1,n),repmat(b.',n,1))>0);
    member=mod(floor(masks(:,i)./(2.^(0:m-1))),2)>0;
    volume=volume.*sum(member(2:end,:),2);
    for j=1:size(vertices,2)
        values=repmat(vertices(:,j,i).',n+1,1);
        values(~member)=-inf;
        high{i}(:,j)=max(values,[],2);
        values(~member)=inf;
        low{i}(:,j)=min(values,[],2);
    end
end
assert(nnz(overlap)==n && sum(volume)==m^6)
lo=cat(3,low{:}); hi=cat(3,high{:});
J=size(vertices,2);
peaks=zeros(n+1,1);
for t=1:n+1
    x=reshape(hi(t,:,:),J,6);
    y=reshape(lo(t,:,:),J,6);
    lambda=prices(t,7:12).';
    rho=prices(t,13:end).';
    assert(min([lambda;rho])>=0 && max(abs([sum(lambda) sum(rho)]-1))<2e-10)
    lambda=lambda/sum(lambda); rho=rho/sum(rho);
    % Single-LEO x is itself a row vector. Force column indexing.
    selected=reshape(x(cost.index),[],1);
    num=(cost.scale.*selected+cost.plus).*lambda(cost.k);
    den=(cost.c.*y(cost.j,:)+cost.d)*lambda+cost.R*rho;
    assert(isequal(size(num),size(den)) && iscolumn(den) && min(den)>0)
    peaks(t)=max(num./den);
end
initial=peaks(1);
result=max(peaks(2:end));
end
