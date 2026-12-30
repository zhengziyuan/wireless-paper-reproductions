function [W,y,report]=chapter_active(H,G,prev,a,gamma,warm)
% Log-QT beam update with a quadratic dual bound for the whole SOC problem.
u=size(H,1);J=u+size(G,1);
C=[H;G];a=a(:);gamma=gamma(:);
assert(size(C,2)==16 && J==16 && numel(a)==u && numel(gamma)==J-u);
S=H*prev;target=diag(S(:,1:u));S(1:u+1:u*u)=0;
I=1+sum(abs(S).^2,2);
assert(max(abs(target./I-a))<1e-8);
before=sum(log2(1+abs(target).^2./I));
balanced=isempty(warm);
attempts=2;
for j=1:attempts
    try
        if j==1 && ~balanced
            init=warm;
        else
            init=initial(C,prev,a,gamma);
            if j==2 && balanced
                init=rebalance(C,a,gamma,init);
            end
        end
        [W,y,steps]=newton(C,a,gamma,init);
        report=upper(C,W,a,gamma,exp(y(1:J+1)));
        assert(report(6)>=before-1e-6 && report(7)>=report(6)-1e-8);
        report=[report,steps,j-1];
        return
    catch ME
        if j==attempts || (balanced && ~strcmp(ME.identifier,'beam:descent'))
            rethrow(ME)
        end
    end
end
end

function y=rebalance(C,a,gamma,y)
% Only a cold start with no descent may retry here. Scaling the protected
% prices and the power price together leaves their ratios fixed. The
% desired amplitudes are roughly inverse in that scale. Bring a high-power
% initializer closer to the budget before repeating the same Newton solve.
J=size(C,1);R=numel(a)+1:J+1;
for k=1:12
    r=system_at(C,a,gamma,y,false);
    if r(J+1)<=0,break;end
    y(R)=y(R)+min(4,r(J+1)/2);
end
assert(max(abs(y))<90);
end

function [d,L,F,z]=gram(C,x,a)
u=numel(a);J=size(C,1);
d=[x(1:u).*abs(a).^2;x(u+1:J)];
B=x(J+1)*eye(size(C,2))+C'*(d.*C);
L=((B+B')*.5)\C';F=C*L;z=real(diag(F));
assert(all(isfinite(z) & z>0));
end

function y=initial(C,W,a,gamma)
u=numel(a);J=size(C,1);
S=C*W;v=diag(S);S(1:J+1:end)=0;
I=1+sum(abs(S).^2,2);
lam=1./(1+abs(v(1:u)).^2./I(1:u));
price=lam.'*abs(a).^2;
mu=max(price/100,1e-3);
nu=gamma.*mu./sum(abs(C(u+1:J,:)).^2,2);
p=abs(v(u+1:J)).^2;
for s=1:12
    [~,~,~,z]=gram(C,[lam;nu;mu;p],a);
    nu=gamma.*(1./z(u+1:end)-nu);
    mu=max((price+sum(nu))/100,1e-3);
end
x=[lam;nu;mu;p];
assert(all(x>0));y=log(x);
end

function [r,W,D]=system_at(C,a,gamma,y,derive)
J=size(C,1);u=numel(a);R=u+1:J;x=exp(y);
lam=x(1:u);nu=x(R);[d,L,F,z]=gram(C,x,a);
B=L./z.';T=F./z.';off=T;off(1:J+1:end)=0;
M=abs(off).^2;
n=sum(abs(B).^2,1).';
den=1-d(1:u).*z(1:u);assert(min(den)>0);
des=lam.*a.*z(1:u)./den;
p=[abs(des).^2;x(J+2:end)];I=1+M*p;power=n.'*p;
linear=2*real(conj(a).*des);
t=1+linear-abs(a).^2.*I(1:u);
W=B.*[des;sqrt(p(R))].';
r=[lam.*t-1;log(nu.*z(R).*(1+gamma)./gamma);log(power/100);log(p(R)./(gamma.*I(R)))];
assert(all(isfinite(r)));
if ~derive,D=[];return;end
% Differentiate the normalized Gram factors. The column for log(mu)
% follows by homogeneity in lambda, nu and mu together.
m=numel(y);E=eye(m);
dz=zeros(J,m);
dz(:,1:J)=-abs(F).^2.*d.'./z;
dz(:,J+1)=-1-sum(dz,2);
change=(E(1:u,:)+dz(1:u,:))./den;
dp=[2*p(1:u).*change;p(R).*E(J+2:end,:)];
dc=-2*real(F.*((conj(off).*p.')*T.')).*d.'-2*M*(p.*dz(:,1:J));
dn=-2*real((B'*L).*T.').*d.'-2*n.*dz(:,1:J);
di=M*dp;
di(:,1:J+1)=di(:,1:J+1)+[dc,-sum(dc,2)];
dq=n.'*dp;
dq(1:J+1)=dq(1:J+1)+p.'*[dn,-sum(dn,2)];
dt=linear.*change-abs(a).^2.*di(1:u,:);
D=[lam.*(dt+t.*E(1:u,:)); E(R,:)+dz(R,:);dq/power;E(J+2:end,:)-di(R,:)./I(R)];
assert(all(isfinite(D),'all'));
end

function [W,y,step]=newton(C,a,gamma,y)
for step=0:59
    [r,W,D]=system_at(C,a,gamma,y,true);
    if max(abs(r))<=2e-12,return;end
    dy=D\(-r);rate=min(1,4/max(max(abs(dy)),1.e-15));
    accepted=false;
    for j=1:35
        proposed=y+rate*dy;
        if max(abs(proposed))<90
            try
                test=system_at(C,a,gamma,proposed,false);
                if norm(test)<norm(r)*(1-.0001*rate)
                    y=proposed;accepted=true;break
                end
            catch failure
                if ~strcmp(failure.identifier,'MATLAB:assertion:failed'),rethrow(failure);end
            end
        end
        rate=rate/2;
    end
    assert(accepted,'beam:descent','No active Newton descent');
end
error('No certified active solution')
end

function report=upper(C,W,a,gamma,price)
J=size(C,1);u=numel(a);R=u+1:J;n=size(C,2);
assert(numel(price)==J+1 && min(price)>0);
lam=price(1:u);nu=price(R);mu=price(J+1);
S=C*W;v=diag(S);S(1:J+1:end)=0;
I=1+sum(abs(S).^2,2);sinr=abs(v).^2./I;
t=1+2*real(conj(a).*v(1:u))-abs(a).^2.*I(1:u);
pw=norm(W,'fro')^2;
primal=max([0;pw/100-1;gamma-sinr(R)]);
assert(all(isfinite(t)&t>0) && primal<1e-8);
assert(max(abs(imag(v(R))))<1e-8 && min(real(v(R)))>0);
weights=[lam.*abs(a).^2;nu];
Q=mu*eye(n)+C'*(weights.*C);
self=[weights(1:u);nu.*(1+1./gamma)];
r=zeros(n,J);r(:,1:u)=C(1:u,:)'.*(lam.*a).';
blocks=zeros(n,n,J);low=Inf;scale=0;
for j=1:J
    B=Q-self(j)*(C(j,:)'*C(j,:));
    B=.5*(B+B');
    low=min(low,min(eig(B)));
    scale=max(scale,norm(B,inf));blocks(:,:,j)=B;
end
shift=max(0,-low)+32*n*eps*(1+scale);
res=0;
for j=1:J
    B=blocks(:,:,j)+shift*eye(n);
    U=chol(B);
    res=max(res,norm(B-U'*U,'fro'));
    r(:,j)=r(:,j)-B*W(:,j);
end
assert(res<shift);
tangent=sum(lam.*t-1-log(lam.*t));
physical=(mu+shift)*(100-pw)+nu.'*(abs(v(R)).^2./gamma-I(R));
radius=10+sqrt(pw);stationarity=norm(r,'fro');
gap=max(0,(tangent+physical+2*stationarity*radius+res*radius^2)/log(2));
qt=max([0;t-1-sinr(1:u)]);
assert(isfinite(gap) && gap<=1e-7 && qt<1e-8);
report=[gap primal qt stationarity min(sinr(R)-gamma) sum(log2(t)) sum(log2(1+sinr(1:u)))];
end
