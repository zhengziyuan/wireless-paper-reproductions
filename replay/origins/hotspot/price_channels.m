function s=price_channels(H,G,B,t,w,base,initial,use,pilot,budget)
%PRICE_CHANNELS Batched Newton solution of the protected-price constraints.
% Columns of w are nonnegative shares. No interference term is dropped.
if nargin<10,budget=[25 2];end
if nargin<9,pilot=false;end
if nargin<8,use=true;end
if nargin<7 || isempty(initial),initial=base;end
u=size(B,1); n=size(H,3); k=16-u;
assert(size(w,1)==u && size(w,2)==n && all(w>=0,'all') && max(abs(sum(w,1)-1))<1e-9)
C=H;
if use
    C(k+1:end,:,:)=C(k+1:end,:,:)+pagemtimes(B.*reshape(exp(1i*t),1,[],n),G);
end
T=permute(conj(C),[2 1 3]);
goal=budget(2)/(1+budget(2));
p=[initial(1:k,:);w.*sum(initial(k+1:end,:),1)];
power=sum(p(k+1:end,:),1);
for it=1:35
    A=eye(16)+pagemtimes(T.*reshape(p,1,16,n),C);
    inverseA=pageinv(A);
    V=pagemtimes(inverseA,T);
    if ~pilot
        % One residual correction keeps the receive directions accurate
        % when the signal covariance is large relative to unit noise.
        V=V+pagemtimes(inverseA,T-pagemtimes(A,V));
    end
    R=pagemtimes(C,V);
    if pilot
        d=real(getdiag(R));
        f=d.*p;
        J=eye(16).*reshape(d,16,1,n)-abs(R).^2.*reshape(p,16,1,n);
    else
        % Evaluate fractions with the actual noise and interference powers.
        % Near f=1, direct subtraction of a computed p*d from one loses
        % information that matters in a near-stationary line search.
        off=abs(R).^2.*(1-eye(16));
        noise=reshape(sum(abs(V).^2,1),16,n);
        den=noise+reshape(pagemtimes(reshape(p,1,16,n),off),16,n);
        diagonal=abs(getdiag(R)).^2;
        signal=diagonal.*p;
        combined=signal+den;
        d=diagonal./combined;
        f=signal./combined;
        complement=den./combined;
        J=eye(16).*reshape(d.*complement,16,1,n)-off.*reshape(p,16,1,n);
    end
    system=ones(k+1,k+1,n);
    system(1:k,1:k,:)=J(1:k,1:k,:);
    system(1:k,k+1,:)=pagemtimes(J(1:k,k+1:end,:),reshape(w,u,1,n));
    inverse=pageinv(system);
    residual=[goal-f(1:k,:);budget(1)-sum(p,1)];
    if pilot
        if max(abs(residual),[],'all')<1e-11,break,end
    elseif it>=2 && max(abs(residual),[],'all')<5e-14*(budget(1)/25)
        break
    end
    if it==35,break,end
    change=reshape(pagemtimes(inverse,reshape(residual,k+1,1,n)),k+1,n);
    z=[p(1:k,:);power];
    step=ones(1,n);
    move=change<0;
    if any(move,'all')
        bound=Inf(size(z));
        bound(move)=-.85*z(move)./change(move);
        step=min(step,min(bound,[],1));
    end
    next=z+change.*step;
    reset=(step<1e-5 | any(~isfinite(next),1));
    if any(reset)
        next(:,reset)=[base(1:k,reset);zeros(1,sum(reset))];
    end
    power=next(k+1,:);
    p=[next(1:k,:);power.*w];
end
assert(max(abs(residual),[],'all')<1e-11 && all(p>=0,'all') && min(power)>0)
assert(max(f,[],'all')<1)
if pilot
    rate=-sum(log1p(-f(k+1:end,:)),1)/log(2);
    D=(1/log(2))./(1-f(k+1:end,:));
else
    rate=sum(log1p(signal(k+1:end,:)./den(k+1:end,:)),1)/log(2);
    D=(1/log(2))./complement(k+1:end,:);
end
gradient=reshape(pagemtimes(reshape(D,1,u,n),J(k+1:end,:,:)),16,n);
right=[gradient(1:k,:);sum(w.*gradient(k+1:end,:),1)];
lambda=reshape(pagemtimes(reshape(right,1,k+1,n),inverse),k+1,n);
project=reshape(pagemtimes(reshape(lambda(1:k,:),1,k,n),J(1:k,k+1:end,:)),u,n);
g=(gradient(k+1:end,:)-project-lambda(k+1,:)).*power;
a=zeros(size(t));
if use
    % Only the final u rows can change when rotating a surface.
    coeff=[-lambda(1:k,:);D].*p;
    P=eye(16)-R.*reshape(p,1,16,n);
    if ~pilot,P=(1-eye(16)).*P+eye(16).*reshape(complement,16,1,n);end
    L=pagemtimes(V.*reshape(coeff,1,16,n),P(:,k+1:end,:));
    effect=pagemtimes(G,L).*permute(B,[2 1 3]);
    a=-2*imag(exp(1i*t).*reshape(sum(effect,2),[],n));
end
s=struct('power',p,'gs',g,'gp',a,'rate',rate,'fraction',f,'inner',it);
end

function d=getdiag(A)
n=size(A,1);C=reshape(A,n^2,[]);
d=C(1:n+1:end,:);
end
