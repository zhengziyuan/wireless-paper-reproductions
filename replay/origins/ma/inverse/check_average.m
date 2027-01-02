function result=check_average(ids,limit,root,frames)
%CHECK_AVERAGE Compare physical outputs from five locations per layout.
% ids are zero-based, with 0 = -20 dB and 10 = 30 dB. A complete call
% evaluates 550 layouts. check_average(0:10,1) is a smaller check.
% check_average(0:10,50,[],true) tests the three geometry-only alternatives.
here=fileparts(mfilename('fullpath'));
if nargin<1,ids=0:10;end
if nargin<2,limit=50;end
if nargin<3 || isempty(root),root=fileparts(here);end
if nargin<4,frames=false;end
if ischar(frames) && strcmp(frames,'multi')
    result=check_search(ids,limit,root,here);
    return
end
assert(numel(unique(ids))==numel(ids) && all(ismember(ids,0:10)) && ismember(limit,1:50))
get=@(r,k)jsondecode(fileread(fullfile(r,[k '.json'])));
geometry=get(root,'inputs/geometry');
n=6;m=5;
if frames
    frame=cell(limit,1);
    for j=1:limit
        frame{j}=get(here,sprintf('frame/layout-%02d',j-1));
        assert(frame{j}.layout==j-1)
    end
    tags={'common','lattice','warm'};
else
    a=get(root,'inputs/fields-00');
    b=get(root,'inputs/fields-25');
    z=complex(cat(1,a.real,b.real),cat(1,a.imag,b.imag));
    overlays={get(root,'second_stage'),get(root,'contacts')};
    fixed=.5*[mod((0:n-1)',3)-1,floor((0:n-1)'/3)-.5];
    tags={'fixed','original','repeat','inverse','rate'};
end
errors=zeros(1,9);
[points,weights]=gauss(92);
count=0;
for ix=reshape(ids,1,[])
    db=5*ix-20;
    if frames
        k=10^(db/10);
    else
        if db==20,key='p-100-30';else,key=sprintf('k-6-%d',db+20);end
        base=get(root,['refined/' key]);
        k=base.setup.kappa;
        assert(abs(10*log10(k)-db)<1e-10 && base.setup.n==n && base.setup.m==m && ...
               base.setup.power==1 && base.setup.aperture==2)
        original=base.ZF.positions;
        for block=overlays
            for a=1:numel(block{1}.rows)
                w=one(block{1}.rows,a);
                if w.certified && strcmp(w.key,key) && strcmp(w.mode,'ZF')
                    original(w.layout+1,:,:)=reshape(w.variable,1,n,2);
                end
            end
        end
        table=get(here,sprintf('results/level-%02d',ix));
        assert(numel(table)==50)
    end
    for j=1:limit
        if frames
            items=one(frame{j}.records,ix+1);
            assert(items.db==db)
        else
            row=one(table,j);
            assert(row.layout+1==j && row.db==db && strcmp(row.key,key) && abs(row.kappa-k)<1e-9)
        end
        gain=geometry.gain(j,1:m);
        u=reshape(geometry.folded(j,1:m,:),m,2);
        beta=gain/((k+1)*m);
        if ~frames,raw=permute(reshape(z(j,:,1:n,1:m),10,n,m),[2 3 1]);end
        for l=1:numel(tags)
            if frames
                v=items.(tags{l});
                if l==1,p=frame{j}.common;else,p=v.position;end
            else
                v=row.designs.(tags{l});
                p=v.position;
            end
            assert(isequal(size(p),[n 2]))
            if ~frames && l==1,errors(1)=max(errors(1),max(abs(p-fixed),[],'all'));end
            if ~frames && l==2,errors(1)=max(errors(1),max(abs(p-reshape(original(j,:,:),n,2)),[],'all'));end
            D=(p(:,1)-p(:,1)').^2+(p(:,2)-p(:,2)').^2;
            % Only distinct antenna pairs constrain the separation.
            D(1:n+1:end)=Inf;
            gap=min([min(D,[],'all')-.25, min([3 2]-abs(p),[],'all')]);
            assert(gap>=-2e-9)
            C=sqrt(k)*exp(2i*pi*p*u.');
            S=C'*C;
            [value,invcheck]=by_projector(S,beta,points,weights);
            count=count+1;
            if frames
                errors(2)=max(errors(2),abs(gap-v.margin));
                errors(8)=max(errors(8),abs(value-v.rate));
                continue
            end
            H=(C.*sqrt(gain)+raw)/sqrt(1+k);
            ten=zeros(1,size(raw,3));
            for h=1:numel(ten)
                W=H(:,:,h)\eye(n);
                ten(h)=sum(log2(1+1./(m*sum(abs(W).^2,2))));
            end
            old=real(diag((eye(m)+S/n)\eye(m))).'/(n-m);
            [V,E]=eig(S,'vector');
            E=max(real(E),0);
            % The rank-one upper estimate uses a single nonzero mean.
            % The simplex formula below evaluates its elementary integral.
            single=zeros(m,1);
            for q=1:m,single(q)=factorial(n-1)*corner([E(q);zeros(n-1,1)])/(n-m);end
            tighter=(abs(V).^2*single).';
            exact=(abs(V).^2*spectrum(E)).';
            slow=[sum(log2(1+beta./old)),sum(log2(1+beta./tighter)),sum(log2(1+beta./exact))];
            high=sum(log2(1+beta*(n-m+1+n*k)));
            diff=[abs(gap-v.margin),abs(mean(ten)-v.legacy),abs(slow-[v.L0 v.L1 v.mean_bound]), ...
                  abs(high-v.upper),abs(value-v.rate),max(abs(invcheck-exact)./exact)];
            errors(2:9)=max(errors(2:9),diff);
        end
    end
end
assert(all(isfinite(errors)) && max(errors)<1e-7,mat2str(errors,12))
result=struct('levels',numel(ids),'layouts',numel(ids)*limit,'designs',count,'errors',errors);
end

function x=one(z,j)
if iscell(z),x=z{j};else,x=z(j);end
end

function y=corner(p)
% A repeated-node exponential, evaluated by the native dense matrix exp.
D=diag(-p)+diag(1+p(1:end-1),1);
B=expm(D);
y=B(1,end)/prod(1+p(1:end-1));
end

function b=spectrum(E)
% (n,m)=(6,5), with one extra slack node.
m=5;
v=corner([E;0]);
h=zeros(m,1);
for j=1:m,h(j)=corner([E;0;E(j)]);end
b=zeros(m,1);
for s=0:(2^m-2)
    take=logical(bitget(s,1:m));
    b(~take)=b(~take)+factorial(5-sum(take))*prod(E(take))*(v-sum(h(take)));
end
end

function [t,w]=gauss(n)
% Integral on [0,1].
i=1:n-1;
z=i./sqrt((2*i-1).*(2*i+1));
[R,a]=eig(diag(z,1)+diag(z,-1),'vector');
t=(a+1)/2;
w=R(1,:).^2;
end

function [value,observed]=by_projector(S,beta,t,w)
% Evaluate both scalar integrals for the same physical user. The rate
% expression has a different integration range and change of variable
% from the finite-sum Python calculation.
m=5;
value=0;observed=zeros(1,m);
for i=1:m
    alpha=2+real(S(i,i));
    a=log1p(46*alpha*beta(i)); u=a*t;
    c=log1p(alpha);
    s=expm1(u)/alpha;
    tau=[s./(1+s);expm1(c*t)/alpha];
    G=repmat(S,1,1,numel(tau));
    h=reshape(sqrt(tau),1,1,[]);
    G(i,:,:)=G(i,:,:).*h;
    G(:,i,:)=G(:,i,:).*h;
    A=phi(G,i);
    first=A(1:numel(t));second=A(numel(t)+1:end);
    value=value+a*w*(exp(-s/beta(i)).*(1-first./(1+s).^2)./(-expm1(-u)))/log(2);
    observed(i)=c*w*(second.*exp(c*t))/alpha;
end
end

function A=phi(G,i)
m=5;k=size(G,3);
v=zeros(k,m);p=v;
if exist('pageeig','builtin') || exist('pageeig','file')
    [U,D]=pageeig(G);
    p=reshape(abs(U(i,:,:)).^2,m,k).';
    for q=1:m,v(:,q)=real(reshape(D(q,q,:),k,1));end
else
    for q=1:k
        [U,D]=eig(G(:,:,q),'vector');
        v(q,:)=real(D(:)).';
        p(q,:)=abs(U(i,:)).^2;
    end
end
v=max(0,v);
% Direct subsets on all eigenvalues except the index of the coefficient.
persistent mask C
if isempty(mask)
    mask=logical(bitget(repmat((0:30)',1,m),repmat(1:m,31,1)));
    C=(~mask).*factorial(6-sum(mask,2))/2;
end
products=ones(k,31);
for q=1:m,products(:,mask(:,q))=products(:,mask(:,q)).*v(:,q);end
c=products*C;
% d=2. At each node evaluate the rational transform of the two
% angular polynomials. All eigenvalues may coincide.
step=.085;
x=0:step:4.8;
z=2.6*(1+1i*x).^2;
r=2*step*2.6/pi*(1+1i*x).*exp(z);
r(1)=r(1)/2;
origin=min(v,[],2);
den=ones(k,numel(z));
T=0;B=0;R=0;
for q=1:m
    y=1./(z+(v(:,q)-origin));
    den=den.*y;
    T=T+y.*c(:,q);
    B=B+y.*p(:,q);
    R=R+y.^2.*(c(:,q).*p(:,q));
end
A=2*exp(-origin).*real((den.*(T.*B.^2+2*B.*R))*r.');
assert(min(A)>=-1e-8 && max(A)<1+1e-8)
end

function out=check_search(ids,deep,root,here)
% Recompute the complete set of retained multi-start designs. Box bounds
% follow the full five-column projector and the two-column mean projection.
assert(numel(unique(ids))==numel(ids) && all(ismember(ids,0:99)) && isscalar(deep))
data=jsondecode(fileread(fullfile(root,'inputs','geometry.json')));
ref=cell(2,1);
if any(ids<50),ref{1}=jsondecode(fileread(fullfile(here,'reference-window.json')));end
if any(ids>=50),ref{2}=jsondecode(fileread(fullfile(here,'reference-other.json')));end
[points,weights]=gauss(86);
errors=zeros(1,7);
cases=0;records=0;screened=0;
tags={'weak','strong'};
for ix=reshape(ids,1,[])
    z=jsondecode(fileread(fullfile(here,'multi',sprintf('start-%02d.json',ix))));
    h=one(ref{1+floor(ix/50)},mod(ix,50)+1);
    assert(z.layout==ix && h.layout==ix && numel(z.levels)==11 && numel(z.initial)==32)
    gain=data.gain(ix+1,1:5);
    u=reshape(data.folded(ix+1,1:5,:),5,2);
    a=abs(u(:,1)-u(:,1)');
    b=abs(u(:,2)-u(:,2)');
    width=6*a+4*b;
    lower=@(t)cos(pi*min(1,max(0,width-2*t)));
    radius=.5*(a.*b)./max(hypot(a,b),realmin);
    shortest=.5*min(a,b);
    pairs=max(0,lower(0));
    pairs(1:6:end)=0;
    protected=max(0,(lower(0)+lower(radius)+lower(shortest))/3);
    protected(1:6:end)=0;
    errors(1)=max(errors(1),max(abs(protected-h.correlation),[],'all'));
    for j=1:11
        level=one(z.levels,j);
        v=one(h.values,j);
        assert(level.db==v.db && v.db==5*j-25)
        k=10^(v.db/10);
        c=6*k;
        beta=gain/(5*(1+k));
        simple=log2(1+beta*(2+c));
        orth=physical(c*eye(5),beta,points,weights);
        first=bounded(pairs,c,beta,orth,points,weights);
        second=bounded(protected,c,beta,orth,points,weights);
        errors(2:5)=max(errors(2:5),[max(abs(simple-v.simple(:)')),max(abs(orth-v.orthogonal(:)')),...
                               max(abs(first-v.box(:)')),max(abs(second-v.spaced(:)'))]);
        best=zeros(1,2);
        for m=1:2
            r=level.(tags{m});
            S=gram(r.position,u,k);
            actual=physical(S,beta,points,weights);
            assert(all(actual<second+1e-7))
            best(m)=sum(actual);
            errors(6)=max(errors(6),abs(r.rate-best(m)));
            assert(r.rate>=max(r.scores)-1e-6)
            assert(r.scores(r.best+1)==max(r.scores))
            if deep
                for s=1:32
                    q=one(z.initial,s);
                    S=gram(q.(tags{m}).position,u,k);
                    trial=physical(S,beta,points,weights);
                    errors(7)=max(errors(7),abs(sum(trial)-r.scores(s)));
                    screened=screened+1;
                end
            end
            records=records+1;
        end
        assert(abs(max(best)-level.(level.chosen).rate)<1e-7)
        cases=cases+1;
    end
end
assert(max(errors(1:6))<1e-7 && errors(7)<5e-6,mat2str(errors,12))
out=struct('layouts',numel(ids),'cases',cases,'retained',records,'screened',screened,'errors',errors);
end

function S=gram(p,u,k)
assert(isequal(size(p),[6 2]) && all(abs(p)<[3 2]+2.1e-9,'all'))
D=(p(:,1)-p(:,1)').^2+(p(:,2)-p(:,2)').^2;
D(1:7:end)=Inf;
assert(min(D,[],'all')>=.25-2.1e-9)
A=exp(2i*pi*(p*u.'));
S=k*(A'*A);
end

function r=physical(S,beta,t,w)
r=zeros(1,5);
for j=1:5,r(j)=contribution(S,beta(j),j,t,w);end
end

function y=bounded(f,c,beta,orth,t,w)
y=orth;
for i=1:5
    r=max(f(i,:));
    if r==0,continue,end
    x=c*max(0,1-f(i,:)*f(i,:)'/4);
    S=x*eye(5);S(i,i)=c;
    flat=contribution(S,beta(i),i,t,w);
    pair=contribution(c*[1 r;r 1],beta(i),1,t,w);
    y(i)=min([orth(i),flat,pair]);
end
end

function v=contribution(S,beta,j,t,w)
c=real(S(j,j));
alpha=2+c;
q=log1p(46*alpha*beta);u=q*t;
s=expm1(u)/alpha;
tau=s./(1+s);
if size(S,1)==2
    A=pair_law(c,real(S(1,2))/c,tau);
else
    G=repmat(S,1,1,numel(tau));
    h=reshape(sqrt(tau),1,1,[]);
    G(j,:,:)=G(j,:,:).*h;
    G(:,j,:)=G(:,j,:).*h;
    A=phi(G,j);
end
% Two effective scatter dimensions also in the pair relaxation.
v=q*w*(exp(-s/beta).*(1-A./(1+s).^2)./(-expm1(-u)))/log(2);
end

function a=pair_law(c,r,t)
% Two-column version of the simplex integral. There are eight repeated
% nodes. A scalar shifted contour avoids differences of close eigenvalues.
gap=c*sqrt((1-t).^2+4*t*r^2);
lo=.5*(c*(1+t)-gap);
hi=lo+gap;
b=(c*t-lo)./gap;
step=.072;u=0:step:5.4;
s=4*(1+1i*u).^2;
w=2*step*4/pi*(1+1i*u).*exp(s);
w(1)=w(1)/2;
d=zeros(numel(t),7);
for j=1:7
    d(:,j)=exp(-lo).*real((s.^(j-8)./(s+gap).^j)*w.');
end
a=zeros(size(t));
for j=0:5
    % j copies of the upper eigenvalue in the degree-five angular moment.
    z=factorial(5)*nchoosek(5,j)*(1-b).^(5-j).*b.^j;
    a=a+z.*((6-j)*(6+hi).*d(:,j+1)+(1+j)*(6+lo).*d(:,j+2));
end
assert(min(a)>-1e-8 && max(a)<1+1e-8)
end

