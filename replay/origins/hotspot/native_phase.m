function [t,info]=native_phase(H,G,B,t)
%NATIVE_PHASE Two-stage angle program. Differentiate the channel matrix twice.
n=size(H,3);u=size(B,1);
D=H(1:16-u,:,:);
D=D./sqrt(sum(abs(D).^2,2));
A=eye(16)-pagemtimes(D,'ctranspose',D,'none');
Q=pagemtimes(A,'none',A,'ctranspose');
h=H(end-u+1:end,:,:);
[f0,~,~]=phase_terms(h,G,B,t,Q,false);
i=1:n;r=ones(1,n);calls=r;steps=zeros(1,n);failed=false(1,n);
tol=1e-6;
for outer=1:240
    [v,g,L]=phase_terms(h(:,:,i),G(:,:,i),B(:,:,i),t(:,i),Q(:,:,i),true);
    [p,pred,top]=region(L,g,r(i));
    keep=sum(g.^2,1)>tol^2 | top>tol;
    i=i(keep);
    if isempty(i),break,end
    g=g(:,keep);p=p(:,keep);pred=pred(keep);v=v(keep);
    trial=t(:,i)+p;
    [v1,g1,~]=phase_terms(h(:,:,i),G(:,:,i),B(:,:,i),trial,Q(:,:,i),false);
    steps(i)=steps(i)+1;calls(i)=calls(i)+1;
    delta=v1-v;
    ratio=delta./max(pred,1e-25);
    accept=ratio>=.01 | (abs(delta)<=128*eps*max(abs(v),1) & sum(g1.^2,1)<.5*sum(g.^2,1));
    t(:,i(accept))=trial(:,accept);
    big=i(ratio>.75 & sum(p.^2,1)>.81*r(i).^2);
    small=i(ratio<.25 & ~accept);
    r(big)=min(5,2*r(big));
    r(small)=r(small)/4;
    skip=r(i)<1e-12;failed(i(skip))=true;i=i(~skip);
    if isempty(i),break,end
end
[v,g,L]=phase_terms(h,G,B,t,Q,true);
ng=sqrt(sum(g.^2,1));
curv=zeros(1,n);
for j=1:n,curv(j)=max(eig(L(:,:,j)));end
assert(all(v>=f0-1e-6))
pass=ng<=tol & curv<=tol & ~failed;
info=struct('start',mean(f0),'score',mean(v),'passed',sum(pass),...
    'gradient',max(ng),'curvature',max(curv),'blocked',find(failed)-1,...
    'pending',find(~pass)-1,'mean_steps',mean(steps),'mean_calls',mean(calls));
end

function [v,g,L]=phase_terms(h,G,B,t,Q,second)
m=size(t,1);n=size(t,2);u=size(B,1);
T=B.*reshape(exp(1i*t),1,m,n);
C=h+pagemtimes(T,G);
O=(1-eye(u)).*pagemtimes(C,'none',C,'ctranspose');
E=pagemtimes(C,Q);
F=E-pagemtimes(O,C);
v=reshape(sum(real(E.*conj(C)),[1 2])-.5*sum(abs(O).^2,[1 2]),1,n);
z=effect(G,F,T);
g=-2*imag(z);
L=[];
if ~second,return,end
L=-2*eye(m).*reshape(real(z),m,1,n);
for j=1:m
    D=1i*pagemtimes(T(:,j,:),G(j,:,:));
    Z=pagemtimes(D,'none',C,'ctranspose');
    dO=(1-eye(u)).*(Z+permute(conj(Z),[2 1 3]));
    dF=pagemtimes(D,Q)-pagemtimes(dO,C)-pagemtimes(O,D);
    L(:,j,:)=L(:,j,:)-2*reshape(imag(effect(G,dF,T)),m,1,n);
end
assert(max(abs(L-permute(L,[2 1 3])),[],'all')<1e-9*max(1,max(abs(L),[],'all')))
L=.5*(L+permute(L,[2 1 3]));
end

function a=effect(G,F,T)
n=size(G,3);d=size(G,1);
a=reshape(sum(pagemtimes(G,'none',F,'ctranspose').*permute(T,[2 1 3]),2),d,n);
end

function [p,pred,top]=region(H,g,r)
% Solve in principal-curvature coordinates. The dual variable is constrained
% to be nonnegative and strictly above the largest Hessian eigenvalue.
[m,n]=size(g);a=zeros(m,n);z=a;U=H;
for i=1:n
    [V,b]=eig(H(:,:,i),'vector');
    [z(:,i),order]=sort(b);
    U(:,:,i)=V(:,order);
    a(:,i)=U(:,:,i)'*g(:,i);
end
top=z(end,:);
base=max(0,top)+1e-13*max(1,max(abs(z),[],1));
b=a./(base-z);
border=sum(b.^2,1)>r.^2;
if any(border)
    I=find(border);
    lo=base(I);
    hi=lo+sqrt(sum(a(:,I).^2,1))./r(I);
    for j=1:45
        mid=(lo+hi)/2;
        outside=sum((a(:,I)./(mid-z(:,I))).^2,1)>r(I).^2;
        lo(outside)=mid(outside);
        hi(~outside)=mid(~outside);
    end
    b(:,I)=a(:,I)./(hi-z(:,I));
end
I=find(~border & top>0);
b(end,I)=(1-2*(a(end,I)<0)).*sqrt(max(0,r(I).^2-sum(b(1:end-1,I).^2,1)));
pred=sum(b.*(a+.5*z.*b),1);
p=reshape(pagemtimes(U,reshape(b,m,1,n)),m,n);
end
