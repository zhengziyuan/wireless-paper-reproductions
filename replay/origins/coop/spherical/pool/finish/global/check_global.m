function out=check_global(folder)
%CHECK_GLOBAL Reconstruct the selected global AP upper bounds in base MATLAB.
% Price search is not rerun. The model comes from check_exact('physical',tag)
% and the decomposition below, without using the Python channel arrays.
here=fileparts(mfilename('fullpath'));
if nargin<1, folder=here; end
original=path;
guard=onCleanup(@()path(original)); %#ok<NASGU>
addpath(fileparts(fileparts(fileparts(here))),'-begin')
records=jsondecode(fileread(fullfile(folder,'selected.json')));
assert(numel(records)==216)
tag=cell(216,1);
value=zeros(216,1);
delta=zeros(216,1);
gaps=zeros(216,1);
n=zeros(3,1);
for k=1:216
    q=records(k);
    if k<=120, tag{k}=sprintf('M%03d',k-1);
    else, tag{k}=sprintf('S%03d',k-121); end
    assert(strcmp(tag{k},q.id))
    model=check_exact('physical',tag{k});
    [V,H,R,g,n0]=system_model(model,q.rho(:));
    a=q.lambda(:);
    assert(numel(a)==6 && min(a)>0 && abs(sum(a)-1)<1e-10)
    a=a/sum(a);
    mode=find(strcmp(q.rule,{'raw','paid','scaled'}));
    assert(isscalar(mode))
    n(mode)=n(mode)+1;
    if mode==3
        assert(q.intervals==80 && model.s.single~=0)
        top=normalized_bound(V,H,R,g,n0,a,q.parameter,q.intervals);
    else
        assert(q.parameter==0 || q.parameter==1)
        top=unscaled_bound(V,H,R,g,n0,a,q.parameter,mode==2);
    end
    value(k)=max(top,[],'all');
    delta(k)=abs(value(k)-q.bound);
    gaps(k)=q.upper-value(k);
    assert(isfinite(value(k)) && value(k)>0 && ...
        delta(k)<5e-8*max(1,q.bound) && gaps(k)>0 && q.upper>=q.lower)
end
% Repeat the cross-architecture comparisons using independently computed
% upper bounds, retaining the archived guarded lower witnesses.
pairs=readtable(fullfile(folder,'pairs.csv'),'TextType','string');
assert(height(pairs)==96)
classes=[0,0,0];
for k=1:96
    m=find(strcmp(tag,pairs.multi(k)));
    s=find(strcmp(tag,pairs.single(k)));
    assert(isscalar(m) && isscalar(s) && m<=120 && s>120)
    lo=records(m).lower/max(records(s).upper,value(s));
    hi=max(records(m).upper,value(m))/records(s).lower;
    assert(abs(lo-pairs.ratio_low(k))<1e-8 && abs(hi-pairs.ratio_high(k))<1e-8)
    classes=classes+[lo>1,hi<1,lo<=1 && hi>=1];
end
out=struct('total',numel(tag),'raw',n(1),'paid',n(2),'scaled',n(3),...
    'largest_error',max(delta),'minimum_guard',min(gaps),...
    'classes',classes,'bounds',value);
end

function [V,H,R,g,n0]=system_model(model,rho)
s=model.s; L=model.L;
[N,J]=size(L.T);
K=10^(s.leo_db/10);
T=10^(s.ground_db/10);
rv=.004/(1+T);
m=s.cells;
assert(numel(rho)==J+1 && min(rho)>=0 && abs(sum(rho)-1)<1e-10)
rho=rho/sum(rho);
r=sqrt(T*rv)*L.r;
geom=sqrt(L.gr_gain*1000/1001).*L.gr;
g=[sqrt(1000/1001*L.gn).*L.gd,geom.*r];
n0=1+L.gn/1001+L.gr_gain/1001*(m*.004)+rv*sum(abs(geom).^2,2);
I=eye(N);
R=complex(zeros(N,N,J));
H=complex(zeros(N,1+m,6,J));
V=complex(zeros(N,N,6,J));
for j=1:J
    gt=sqrt(K*L.ng(j)/(1+K))*L.T(:,j);
    R(:,:,j)=rho(1)/s.limit*(gt*gt'+I*(L.ng(j)/(1+K)))+rho(j+1)/s.power*I;
    for i=1:6
        dv=L.nn(j,i)/(1+K);
        av=L.nr(j,i)/(1+K);
        U=sqrt(K*av)*L.U(:,:,i,j);
        H(:,:,i,j)=[sqrt(K*dv)*L.d(:,i,j),U.*r(i,:)];
        V(:,:,i,j)=rv*(U*U')+(dv+av*m*.004)*I;
    end
end
end

function A=herm(B)
A=(B+B')/2;
end

function M=floor_matrix(D)
norms=vecnorm(D);
s=norms(1)-sum(norms(2:end));
M=zeros(size(D,1));
if s>0
    for k=find(norms>0)
        M=M+(2*(k==1)-1)*s/norms(k)*(D(:,k)*D(:,k)');
    end
end
M=herm(M);
end

function y=unit_upper(A,use_schur)
n=size(A,1);
y=real(trace(A))+2*sum(abs(triu(A,1)),'all');
if use_schur
    ref=exp(1i*angle(A(:,1)));
    d=real(conj(ref).*(A*ref));
    Y=herm(diag(d(2:end))-A(2:end,2:end));
    [C,flag]=chol(Y);
    if flag==0
        s=real(A(1,1))+sum(d(2:end))+norm(C'\A(2:end,1))^2;
        y=min(y,s);
    end
end
assert(isfinite(y) && n>=2)
end

function score=unscaled_bound(V,H,R,g,n0,a,r,paid)
lo=n0+max(0,abs(g(:,1))-sum(abs(g(:,2:end)),2)).^2;
hi=n0+sum(abs(g),2).^2;
J=size(R,3);
score=zeros(J,6);
for j=1:J
    for k=1:6
        if paid, M=R(:,:,j)*sum(a); else, M=R(:,:,j)*(a'*lo); end
        for i=1:6
            F=V(:,:,i,j);
            if i~=k && r>0
                F=F+r*floor_matrix(H(:,:,i,j));
            end
            if paid, F=F/hi(i); end
            M=M+a(i)*F;
        end
        M=herm(M);
        [~,flag]=chol(M); assert(flag==0)
        L=H(:,:,k,j);
        A=herm(L'*(M\L));
        z=unit_upper(A,false);
        if paid
            z=z/lo(k);
            for t=1:5
                C=A-z*(g(k,:)'*g(k,:));
                excess=unit_upper(C,t>2)-z*n0(k);
                if excess<0, z=z+excess/hi(k); end
            end
        end
        score(j,k)=a(k)*z;
    end
end
end

function score=normalized_bound(V,H,R,g,n0,a,share,intervals)
% Use direct linear solves at all left endpoints. No spectral expansion of
% the pencil and no channel matrix generated in the other implementation.
assert(share>=0 && share<1 && size(R,3)==1)
scores=zeros(1,6);
L0=V; L1=V; charge=V;
h=zeros(size(H,1),6);
E=H;
span=zeros(1,6);
for i=1:6
    D=H(:,:,i);
    w=D(:,1)'*D;
    p=abs(w)/sum(abs(w));
    z=exp(-1i*angle(w));
    assert(min(p)>0 && p(1)>.5)
    h(:,i)=D*z.';
    E(:,:,i)=(D.*z-h(:,i)*p)./sqrt(p);
    span(i)=(2*p(1)-1)^(-2)-1;
    c=g(i,:)*z.';
    v=(g(i,:).*z-c*p)./sqrt(p);
    beta=share*n0(i);
    b=n0(i)+abs(c)^2/(1+norm(v)^2/(n0(i)-beta));
    b=max(b,n0(i)+max(0,abs(g(i,1))-norm(g(i,2:end),1))^2);
    L0(:,:,i)=V(:,:,i)+b*R;
    L1(:,:,i)=V(:,:,i)+beta*R;
    B=E(:,:,i);
    eps0=max(real(eig(herm(B'*(L1(:,:,i)\B)))));
    charge(:,:,i)=(h(:,i)*h(:,i)')/(1+eps0);
end
for k=1:6
    C=zeros(size(R));
    for i=1:6
        C=C+a(i)*L0(:,:,i);
        if i~=k, C=C+a(i)*charge(:,:,i); end
    end
    M=[h(:,k),E(:,:,k)];
    D=a(k)*L1(:,:,k);
    [~,flag]=chol(herm(D)); assert(flag==0)
    [~,flag]=chol(herm(C)); assert(flag==0)
    for j=1:intervals
        s=span(k)*((j-1)/intervals)^4;
        radius=sqrt(span(k))*(j/intervals)^2;
        Z=herm(M'*((C+s*D)\M));
        top=real(Z(1,1))+2*radius*norm(Z(2:end,1),2)+radius^2*norm(Z(2:end,2:end),'fro');
        scores(k)=max(scores(k),a(k)*top);
    end
end
score=scores;
end
