function rows=start_sidelobes(first,last)
% Full PSLR opponents and all scheduled smoothing values at fixed starting phases.
% Zero-based indices in the half-open interval [first,last).
assert(0<=first && first<last && last<=6000 && first==floor(first) && last==floor(last));
[A,E]=meshgrid([0 45 90],[30 50 70]);
[az,el]=meshgrid(linspace(0,90,60),linspace(30,70,60));
a=[reshape(A.',[],1);reshape(az.',[],1)];
e=[reshape(E.',[],1);reshape(el.',[],1)];
[cc,rr]=meshgrid(0:19);
p=reshape(rr.',1,[]);t=reshape(cc.',1,[]);
C=exp((2i*pi/3)*(sind(e).*cosd(a)*p+sind(e).*sind(a)*t));
opponents=cell(1,9);
for k=1:9
    take=abs(a-a(k))>22.5 | abs(e-e(k))>10;
    take(1:9)=true;take(k)=false;
    opponents{k}=find(take);
end
assert(isequal(cellfun(@numel,opponents),[3383,3158,3383,3158,2708,3158,3383,3158,3383]));
loc=zeros(256,25);idx=reshape(1:400,20,20);
for k=0:24
    r=floor(k/5);c=mod(k,5);
    loc(:,k+1)=reshape(idx(c+(1:16),r+(1:16)),[],1);
end
state=241219071;
for j=1:881*first,state=mod(state*16807,2147483647);end
rows=zeros(last-first,47);
for i=first:last-1
    u=zeros(881,1);
    for j=1:881
        state=mod(16807*state,2147483647);
        u(j)=state/2147483647;
    end
    X=reshape(u(1:225),25,9).';
    X=X./sum(X,2);
    phi=exp(2i*pi*u(226:625));
    theta=exp(2i*pi*u(626:end));
    V=repmat(phi,1,25);
    for k=1:25
        V(loc(:,k),k)=phi(loc(:,k)).*theta;
    end
    S=10^(-7.388)*abs(C*V).^4;
    Q=zeros(9,25,15);
    for k=1:9
        R=S(k,:)./(S(opponents{k},:)+1e-12);
        m=min(R,[],1);Q(k,:,15)=m;
        w=exp((m-R)/10);
        for j=1:14
            mu=10/2^(j-1);
            Q(k,:,j)=m-mu*log(sum(w,1));
            if j~=14,w=w.*w;end
        end
        assert(all(m-Q(k,:,14)>=-1e-12,'all'));
        assert(all(m-Q(k,:,14)<=mu*log(numel(opponents{k}))+1e-10,'all'));
    end
    assert(min(diff(Q,1,3),[],'all')>=-1e-10);
    [~,j]=max(X,[],2);
    which=sub2ind([9,25],(1:9)',j);
    a1=reshape(min(sum(X.*Q,2),[],1),1,15);
    q=reshape(Q,225,15);a2=min(q(which,:),[],1);
    a3=reshape(min(max(Q,[],2),[],1),1,15);
    assert(all(a1<=a3+1e-10) && all(a2<=a3+1e-10));
    rows(i-first+1,:)=[i state a1(1:14) a2(1:14) a3(1:14) a1(15) a2(15) a3(15)];
end
assert(all(isfinite(rows),'all'));
end
