function out=cross_check(directory,exchange)
%CROSS_CHECK Reconstruct all blocks from the original fields and two paired
% solution exchanges. The standalone form accepts regenerated files.
folder=fileparts(mfilename('fullpath'));
root=fileparts(fileparts(folder));
if nargin<2
    if nargin<1,directory=folder;end
    for j=0:5:45
        exchange.fields{j/5+1}=fullfile(directory,sprintf('noise-%02d.mat',j));
    end
    for name={'archived','mapped','physical','aligned'}
        k=name{1};
        for j=0:2:48
            exchange.(k){j/2+1}=fullfile(directory,sprintf('%s-%02d.mat',k,j));
        end
    end
end
geo=packet(root,'inputs/geometry');
a=packet(root,'inputs/fields-00');
b=packet(root,'inputs/fields-25');
old=cat(1,complex(a.real,a.imag),complex(b.real,b.imag));
assert(isequal(size(old),[50,10,8,7]))
noise=nan(8,7,1000,50);
for j=1:10
    f=load(exchange.fields{j});
    assert(isequal(double(f.ids(:))',5*(j-1)+(0:4)))
    noise(:,:,:,double(f.ids)+1)=permute(f.noise,[3 4 2 1]);
end
data=packet(root,'refined/k-6-5');
k=data.setup.kappa;
assert(data.setup.n==6 && data.setup.m==5 && data.setup.power==1 && abs(10*log10(k)+15)<1e-10)
sites.MRT=data.MRT.positions;
sites.ZF=data.ZF.positions;
for group={'second_stage','contacts'}
    j=packet(root,group{1});
    for ix=1:numel(j.rows)
        v=one(j.rows,ix);
        if v.certified && strcmp(v.key,'k-6-5')
            sites.(v.mode)(v.layout+1,:,:)=reshape(v.variable,1,6,2);
        end
    end
end
fixed=.5*[mod((0:5)',3)-1,floor((0:5)'/3)-.5];
error=zeros(1,9);
seen=0;
for name={'archived','mapped','physical','aligned'}
    tag=name{1};
    item=packet(directory,tag);
    small=any(strcmp(tag,{'archived','mapped'}));
    polar=any(strcmp(tag,{'mapped','aligned'}));
    count=1000-990*small;
    w=nan(50,count,2,5);
    for j=1:numel(exchange.(tag))
        q=load(exchange.(tag){j});
        g=double(q.ids(:))+1;
        assert(numel(unique(g))==numel(g) && all(isnan(w(g,:,:,:)),'all'))
        w(g,:,:,:)=q.weights;
    end
    assert(all(isfinite(w),'all'))
    B=zeros(50,count/10,4);
    for g=1:50
        u=reshape(geo.folded(g,1:5,:),5,2);
        gain=sqrt(reshape(geo.gain(g,1:5),1,5));
        if small
            Z=permute(reshape(old(g,:,1:6,1:5),count,6,5),[2 3 1]);
        else
            Z=noise(1:6,1:5,:,g).*gain;
        end
        H=air(fixed,u,gain,k,Z,polar);
        L=air(reshape(sites.MRT(g,:,:),6,2),u,gain,k,Z,polar);
        R=air(reshape(sites.ZF(g,:,:),6,2),u,gain,k,Z,polar);
        p=permute(w(g,:,:,:),[4 3 2 1]);
        [x,e]=rates(H,H,p(:,1,:));
        [y,t]=rates(L,R,p(:,2,:));
        error(1:5)=max([error(1:5);e;t],[],1);
        error(6)=max(error(6),max(abs(mean([x,y],1)-item.layout(g,:))));
        error(7)=max(error(7),max(abs(std(y-x)-item.sd(g,:))));
        B(g,:,:)=mean(reshape(y-x,10,count/10,4),1);
        seen=seen+2*count;
    end
    m=reshape(mean(B,1),[],4);
    s=reshape(std(B,0,1),[],4);
    error(8)=max(error(8),max(abs(m(:)-item.blocks(:))));
    error(9)=max(error(9),max(abs(s(:)-item.cluster(:))));
end
assert(seen==202000 && error(5)<=1e-5 && max(error([1:4,6:9]))<1e-7)
out=struct('compared',seen,'errors',error);
end

function h=air(r,u,gain,k,Z,polar)
A=exp(2i*pi*r*u.').*gain;
if polar
    [U,~,V]=svd(A);
    T=U*blkdiag(V',1);
    Z=pagemtimes(T,Z);
end
h=(sqrt(k)*A+Z)/sqrt(1+k);
end

function [values,d]=rates(H,B,x)
m=size(H,2);
n=size(H,1);
count=size(H,3);
g=sum(abs(H).^2,1);
D=H./sqrt(g);
gain=abs(pagemtimes(H,'ctranspose',D,'none')).^2;
leak=gain.*(1-eye(m));
a=permute(g./sum(g,2),[2 1 3]);
ref=rate(gain,leak,a);
[v,df]=rate(gain,leak,x);
gap=max(df,[],2)-pagemtimes(df,x);
% Direct least-squares left inverse. Check the response and its power
% for every draw without forming or inverting normal equations.
if exist('pagemldivide','builtin') || exist('pagemldivide','file')
    C=pagemldivide(B,eye(n));
else
    C=zeros(m,n,count);
    for z=1:count,C(:,:,z)=B(:,:,z)\eye(n);end
end
cost=sum(abs(C).^2,2);
sorted=sort(cost,1);
levels=(1+cumsum(sorted,1))./(1:m)';
w=max(min(levels,[],1)-cost,0);
equal=sum(log2(1+1./(m*cost)),1);
water=sum(log2(1+w./cost),1);
d=[max(abs(sum(x,1)-1),[],'all'),max(0,-min(x,[],'all')), ...
   max(abs(pagemtimes(C,B)-eye(m)),[],'all'), ...
   max([0;ref(:)-v(:);equal(:)-water(:);reshape(abs(sum(w,1)-1),[],1)]),max(gap,[],'all')];
values=reshape([ref(:),v(:),equal(:),water(:)],count,4);
end

function [v,df]=rate(G,L,p)
i=1+pagemtimes(L,p);
s=pagemtimes(G-L,p);
v=sum(log2(1+s./i),1);
df=sum(G./(i+s)-L./i,1)/log(2);
end

function q=packet(folder,k)
q=jsondecode(fileread(fullfile(folder,[k '.json'])));
end

function q=one(z,i)
if iscell(z),q=z{i};else,q=z(i);end
end
