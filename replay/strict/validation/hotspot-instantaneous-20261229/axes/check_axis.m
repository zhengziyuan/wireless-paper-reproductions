function out=check_axis(file)
% Rebuild every fixed and optimized-phase upper bound from shared inputs.
t=load(file);u=double(t.users);
n=size(t.phi,1);r=numel(t.db);
assert(n==t.stop-t.start && 1<=u && u<=6 && all(abs(abs(t.phi)-1)<1e-12,'all'));
assert(size(t.zg,2)==16-u && size(t.zr,2)==u);
peak=zeros(r,3);means=peak;slack=inf;clock=tic;
power_error=zeros(r,2);excluded=zeros(r,1);
for c=1:r
    id=int2str(c-1);
    expected=t.(['bounds',id]);
    D=transform(t,'d',id);G=transform(t,'g',id);
    L=transform(t,'l',id);R=transform(t,'r',id);
    results=nan(n,3);cost=zeros(n,2);
    mask=logical(t.(['valid',id])(:));
    for i=1:n
        H=reshape(D(i,:,:),u,16);
        A=reshape(L(i,:,:),25,16);
        C=reshape(R(i,:,:),u,25);
        [Z,P,least,cost(i,:)]=prices(reshape(G(i,:,:),16-u,16));
        slack=min(slack,least);
        assert(mask(i)==(cost(i,2)<100) && mask(i)==(P>0));
        if ~mask(i)
            assert(P<-1e-6 && all(isnan(expected(i,:))));
            continue
        end
        reflected=(C.*t.phi(i,:))*A;
        results(i,:)=[tangent(H/Z,P),tangent((H+reflected)/Z,P),anyPhase(H/Z,A/Z,C,P)];
    end
    excluded(c)=sum(~mask);
    power_error(c,:)=max(abs(cost-t.(['watts',id])),[],1);
    if any(mask)
        assert(all(isfinite(expected(mask,:)),'all'));
        peak(c,:)=max(abs(expected(mask,:)-results(mask,:)),[],1);
        means(c,:)=mean(results(mask,:),1);
    end
    assert(max(peak(c,:))<1e-8 && max(power_error(c,:))<1e-8);
end
out=struct('users',u,'first',t.start,'last',t.stop,'levels',t.db,'peak',peak,'means',means,...
           'power_error',power_error,'excluded',excluded,'min_eigenvalue',slack,'elapsed',toc(clock),'n',n*r);
end

function X=transform(t,key,id)
z=t.(['z',key]);
mu=t.([key,'m',id]);
s=t.([key,'s',id]);
assert(numel(mu)==size(z,2)*size(z,3));
X=reshape(mu,1,size(z,2),size(z,3))+reshape(s,1,size(z,2),size(z,3)).*z;
end

function [Z,B,lo,cost]=prices(G)
v=zeros(size(G,1),1);
gamma=10^.3-1.e-5;
a=gamma/(1+gamma);
for j=1:24
    S=eye(16)+G'*(v.*G);
    T=S\G';
    v=a./real(sum(G.*T.',2));
end
v=v*(1-1e-6);
S=eye(16)+G'*(v.*G);
S=(S+S')/2;
Z=chol(S);
lo=Inf;
for k=1:numel(v)
    M=S-v(k)/a*(G(k,:)'*G(k,:));
    lo=min(lo,min(eig((M+M')/2)));
end
B=100+1e-5-sum(v);
assert(min(v)>0 && lo>1e-10);
L=Z\(Z'\G');
L=L./vecnorm(L);
F=abs(G*L).^2;
h=diag(F);
F(1:size(F,1)+1:end)=0;
target=10^.3;
p=(diag(h/(target+1.e-9))-F)\ones(numel(h),1);
W=L.*sqrt(p).';
snr=h.*p./(1+F*p);
assert(min(p)>0 && all(snr>target & snr<target+1.e-7));
cost=[sum(v),norm(W,'fro')^2];
assert(diff(cost)>1e-8);
end

function v=tangent(H,P)
G=H*H';n=size(H,1);
p=ones(n,1)*(P/n);
if n>1
    for j=1:120
        slope=real(diag((eye(n)+G.*p.')\G));
        p=p.*slope;
        p=P*p/sum(p);
    end
end
J=eye(16)+H'*(p.*H);
U=chol((J+J')/2);
s=sum(abs(H/U).^2,2);
excess=P*max(s)-p.'*s;
assert(min(p)>=0 && excess>=-1.e-9);
v=2*sum(log2(diag(U)))+max(0,excess)/log(2);
end

function optimum=anyPhase(D,A,C,P)
u=size(D,1);T=zeros(26,16,u);
for i=1:u
    T(:,:,i)=[D(i,:);C(i,:).'.*A];
end
W=reshape(permute(T,[1 3 2]),26*u,16);
S=W'*W/u;
[V,d]=eig((S+S')/2,'vector');
[d,ix]=sort(real(d));V=V(:,ix);
X=W*V;
coherent=max(sum(abs(reshape(X(:,end),26,u)),1).^2);
optimum=Inf;
for factor=[1,2,4,8]
    y=factor*max(0,d);y(end)=coherent;
    t=1./(1+P*y);
    maximum=0;
    for i=1:u
        U=X(26*i-25:26*i,:);
        J=(U.*t.')*U';
        J=(J+J')/2;
        v=sum(abs(J),2);
        assert(min(v)>0);
        eta=max(eig(J./(sqrt(v)*sqrt(v).')))+1e-10;
        [~,failed]=chol(diag(eta*v)-J);
        assert(~failed && eta>0 && eta<1+1e-8);
        maximum=max(maximum,eta*sum(v));
    end
    optimum=min(optimum,(sum(t-1-log(t))+P*maximum)/log(2));
end
end
