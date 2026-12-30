function out=rank_six(job)
% Figure 20. Native finite-set search with an exact final comparison.
assert(job.N==6 && job.M==5 && job.kappa==100 && job.power==1 && job.A==2 && job.figure==20);
d=job.point;
assert(d>=3 && d<=6 && job.brute_force_D==d);
assert(isequal(job.region_lower(:),[-1.6;-1.6]) && isequal(job.region_upper(:),[1.6;2.4]));
theta=job.geometry.elevation(:);phi=job.geometry.azimuth(:);
dir=[cos(theta).*sin(phi) sin(theta)];
beta=1e-4*job.geometry.distances_m(:)'.^(-2.8);
[y,x]=ndgrid(linspace(-1.6,2.4,d),linspace(-1.6,1.6,d));
grid=[x(:),y(:)];
w=exp(2i*pi*(grid*dir'));
pair=nchoosek(1:5,2);z=zeros(d*d,10);
for j=1:10
    z(:,j)=exp(2i*pi*(grid*(dir(pair(j,1),:)-dir(pair(j,2),:))'));
end
P=struct('beta',beta,'diffs',z,'waves',w,'factor',sqrt(100/101));
v=[w,z];f=zeros(d*d,30);f(:,1:2:end)=real(v);f(:,2:2:end)=imag(v);
out.primitive={grid,beta,P.factor,f};
assert(min(diff(unique(grid(:,1))))>.5 && min(diff(unique(grid(:,2))))>.5);
sets=nchoosek(1:d^2,6);
n=size(sets,1);assert(n==nchoosek(d*d,6));
score=zeros(n,2);res=0;
for a=1:8192:n
    ids=a:min(n,a+8191);
    V=sets(ids,:);
    L=numel(ids);
    cross=zeros(L,5);
    for k=1:10
        u=pair(k,1);v2=pair(k,2);
        phase=abs(sum(reshape(z(V(:),k),L,6),2)).^2;
        s=beta(u)*beta(v2)*(6*201+1e4*phase)/(101^2);
        cross(:,u)=cross(:,u)+s;
        cross(:,v2)=cross(:,v2)+s;
    end
    score(ids,1)=prod(1+(36+6*201/101^2)*beta.^2./(cross+6e-11*sum(beta)),2);
    p=permute(reshape(P.factor*w(V(:),:),L,6,5),[2,3,1]);
    C=eye(5)/101+pagemtimes(p,'ctranspose',p,'none')/6;
    invC=zeros(5,5,L);
    for h=1:L,invC(:,:,h)=inv(C(:,:,h));end
    res=max(res,max(abs(pagemtimes(C,invC)-eye(5)),[],'all'));
    vals=real(reshape(invC,25,L));
    dia=vals(1:6:end,:)';
    assert(max(abs(invC),[],'all')<102 && min(dia,[],'all')>.99 && res<1e-10);
    score(ids,2)=prod(1+beta./(5e-11*dia),2);
end
assert(all(isfinite(score),'all') && min(score,[],'all')>=1);
sc=permute(complex(job.nlos_re,job.nlos_im),[2,3,1]);
assert(isequal(size(sc),[6,5,1000]));
modes={'MRT','ZF'};
for j=1:2
    k=modes{j};
    peak=max(score(:,j));
    final=sets(score(:,j)>=peak*(1-1e-5),:);
    [i,t,exact]=exact_six(P,final,k);
    H=(10*w(i,:)+sc).*sqrt(beta/(1e-11*101));
    stats=eval_six(H,k);
    stats.indices=i-1;
    stats.product=exact;
    stats.total=n;
    stats.finalists=size(final,1);
    stats.ties=t;
    stats.screening_max=peak;
    stats.residual=res;
    out.(k)=stats;
end
end

function stats=eval_six(H,mode)
if strcmp(mode,'MRT')
    W=H./sqrt(sum(abs(H).^2,[1,2]));
else
    W=zeros(size(H));
    for j=1:size(H,3)
        h=H(:,:,j);
        w=h/(h'*h);
        W(:,:,j)=w./sqrt(5*sum(abs(w).^2,1));
    end
end
power=max(abs(sum(abs(W).^2,[1,2])-1),[],'all');
Z=abs(pagemtimes(H,'ctranspose',W,'none')).^2;
D=reshape(Z,25,[]);sig=D(1:6:end,:);D(1:6:end,:)=0;
rate=sum(log2(1+sig./(1+reshape(sum(reshape(D,5,5,[]),2),5,[]))),1);
leak=0;
if strcmp(mode,'ZF'),leak=sqrt(max(D,[],'all')*1.e-11);end
assert(all(isfinite(rate)) && min(rate)>0 && power<1e-8 && leak<1e-9);
stats=struct('rates',rate,'mean',mean(rate),'power_error',power,'leak',leak);
end
