function [p,bound,limit]=count_cdf(d,R,m,v,a)
% Conditional on N ~ Pois(s), the positive power in units of its
% eigenvalue is Gamma(N+1,1). K | Y ~ Pois(Y) for scaled noise plus
% interference Y. Success is exactly Pr(K <= N).
D=diag(sqrt(v));
Q=D*(d*d'-a*(R*R'))*D;
[U,V]=eig((Q+Q')/2,'vector');
[lambda,j]=max(V);
assert(lambda>0 && sum(V>1e-9*lambda)==1)
rho=abs(U'*(D\m')).^2;
s=rho(j);
rho(j)=[];V(j)=[];
b=max(-V/lambda,0);
c=a/lambda;
r=b./(1+b);
t=rho./(1+b);
% P_K(0) and a recursion from differentiating its probability
% generating function. Accumulate geometric sums per eigenvalue.
logscale=-c-sum(log1p(b)+rho.*r);
limit=ceil(s+14*sqrt(s+1)+50);
h=limit+1;
if s>0
    bound=exp(h*(1+log(s/h))-s);
    u=(0:limit)';
    pn=exp(-s+u.*log(s)-gammaln(1+u));
else
    bound=0;pn=zeros(limit+1,1);pn(1)=1;
end
assert(abs(sum(pn)-1)<5e-10)
pk=zeros(limit+1,1);pk(1)=exp(logscale);
A=zeros(size(r));B=A;x=1;
for k=1:limit
    A=r.*(A+x);
    B=r.*B+A;
    x=(c*x+sum(A)+t'*B)/k;
    if x>1e120
        A=A*1e-120;B=B*1e-120;x=x*1e-120;logscale=logscale+120*log(10);
    end
    pk(k+1)=exp(logscale+log(x));
end
p=1-pn'*cumsum(pk);
assert(p>=-1e-9 && p<1+1e-9 && sum(pk)<1+1e-9)
end
