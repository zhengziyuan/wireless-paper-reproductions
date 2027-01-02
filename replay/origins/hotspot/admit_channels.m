function [base,valid,check]=admit_channels(H,u,budget)
%ADMIT_CHANNELS Independent downlink and dual bounds for unit noise. Budget is [watts, SINR].
if nargin<3,budget=[25 2];end
gamma=budget(2);goal=gamma/(1+gamma);
k=16-u; D=H(1:k,:,:); N=size(D,3);
T=permute(conj(D),[2 1 3]);
gram=pagemtimes(D,T);
p=gamma*real(getdiag(pageinv(gram)));
for it=1:30
    Y=eye(16)+pagemtimes(T.*reshape(p,1,k,N),D);
    V=pagemtimes(pageinv(Y),T);
    F=pagemtimes(D,V);
    d=real(getdiag(F));
    if max(abs(p.*d-goal),[],'all')<5e-11,break,end
    % Hold the current uplink directions and solve a linear power system.
    mat=(1+gamma)*eye(k).*reshape(d.^2,k,1,N)-gamma*permute(abs(F).^2,[2 1 3]);
    noise=gamma*permute(sum(abs(V).^2,1),[2 1 3]);
    proposal=reshape(pagemtimes(pageinv(mat),noise),k,N);
    assert(min(proposal,[],'all')>0)
    p=proposal;
end
assert(it<=30 && max(abs(p.*d-goal),[],'all')<5e-11)
A=abs(F).^2;
rhs=ones(k,1,N)*gamma;
gain=pagemtimes(pageinv((1+gamma)*eye(k).*A-gamma*A),rhs);
assert(min(gain,[],'all')>0)
W=V.*permute(sqrt(gain),[2 1 3]);
P=reshape(sum(abs(W).^2,[1 2]),1,N);
R=abs(pagemtimes(D,W)).^2;
ratios=getdiag(R)./(1+reshape(sum(R.*(1-eye(k)),2),k,N));
err=max(abs(ratios-gamma),[],'all');
t=p*(1-1e-6);
Y=eye(16)+pagemtimes(T.*reshape(t,1,k,N),D);
R=pagemtimes(D,pagemtimes(pageinv(Y),T));
slack=1-(1+1/gamma)*t.*real(getdiag(R));
lower=sum(t,1);
valid=P<budget(1)-1e-7;
assert(err<1e-8 && min(slack,[],'all')>0 && all(lower<=P+1e-10))
assert(all(valid | lower>budget(1)+1e-7))
base=[p;zeros(u,N)];
check=struct('count',sum(valid),'minimum',min(P),'maximum',max(P),...
    'excluded',find(~valid)-1,'slack',min(slack,[],'all'),'protected_error',err);
end

function d=getdiag(A)
n=size(A,1);C=reshape(A,n^2,[]);
d=C(1:n+1:end,:);
end
