function r=backmap(H,G,B,t,p,use,budget)
%BACKMAP Recover every beam and compare physical rates with uplink values.
if nargin<7,budget=[25 2];end
n=size(H,3);u=size(B,1);k=16-u;
C=H;
if use,C(k+1:end,:,:)=C(k+1:end,:,:)+pagemtimes(B.*reshape(exp(1i*t),1,[],n),G);end
T=permute(conj(C),[2 1 3]);
V=pagemtimes(pageinv(eye(16)+pagemtimes(T.*reshape(p,1,16,n),C)),T);
V=V./sqrt(sum(abs(V).^2,1));
M=abs(pagemtimes(C,V)).^2;
interference=M.*(1-eye(16));
uplink=reshape(pagemtimes(reshape(p,1,16,n),interference),16,n);
ratio=getdiag(M).*p./(1+uplink);
% A normalized desired term avoids inverting zero target SINR.
system=eye(16).*reshape(1+uplink,16,1,n)-interference.*reshape(p,16,1,n);
b=pagemtimes(pageinv(system),reshape(p,16,1,n));
assert(min(b,[],'all')>-1e-9)
W=V.*permute(sqrt(max(0,b)),[2 1 3]);
R=abs(pagemtimes(C,W)).^2;
physical=getdiag(R)./(1+reshape(sum(R.*(1-eye(16)),2),16,n));
power=reshape(sum(abs(W).^2,[1 2]),1,n);
residual=max(abs(physical-ratio)./(1+abs(ratio)),[],'all');
margin=min(physical(1:k,:),[],1)-budget(2);
assert(residual<1e-7 && min(margin)>-1e-8 && max(abs(power-budget(1)))<1e-7)
r=struct('W',W,'rates',log2(1+physical(k+1:end,:)),...
    'power',power,'margin',margin,'error',residual);
end

function d=getdiag(A)
n=size(A,1);C=reshape(A,n^2,[]);
d=C(1:n+1:end,:);
end
