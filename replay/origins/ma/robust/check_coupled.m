function out=check_coupled(keys,fields,weights)
%CHECK_COUPLED Rebuild physical rates under independent diffuse fading.
% With no arguments, checks the first draw of every published layout.
% For a complete Monte Carlo check, pass a key, a cell array of the
% ten noise MAT paths and a cell array of that key's weight MAT paths.
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
geo=packet(root,'inputs/geometry');
initial=packet(root,'second_stage');
contact=packet(root,'contacts');
fullcheck=nargin==3;
if fullcheck
    assert(numel(fields)==10)
    diffuse=zeros(8,7,1000,50);
    for j=1:10
        Z=load(fields{j},'ids','noise');
        assert(isequal(double(Z.ids(:))',5*(j-1)+(0:4)))
        diffuse(:,:,:,double(Z.ids)+1)=permute(Z.noise,[3 4 2 1]);
    end
    per=1000;
    keys={char(keys)};
else
    assert(nargin==0)
    ww=packet(folder,'first');
    diffuse=permute(complex(ww.real,ww.imag),[2 3 4 1]);
    per=1;
    files=dir(fullfile(folder,'results','*.json'));
    keys=cellfun(@(s)s(1:end-5),{files.name},'UniformOutput',false);
    assert(numel(keys)==61)
end
err=zeros(1,10);
states=0;
for j=1:numel(keys)
    key=keys{j};
    data=packet(root,['refined/' key]);
    n=data.setup.n;
    m=data.setup.m;
    k=data.setup.kappa;
    P=data.setup.power;
    saved=packet(folder,['results/' key]);
    assert(strcmp(saved.key,key) && saved.count==1000 && numel(saved.rows)==50)
    fixed=.5*[mod((0:n-1)',n/2)-(n/2-1)/2,floor((0:n-1)'/(n/2))-.5];
    pos.MRT=data.MRT.positions;
    pos.ZF=data.ZF.positions;
    for stack={initial.rows,contact.rows}
        for a=1:numel(stack{1})
            v=one(stack{1},a);
            if v.certified && strcmp(v.key,key)
                pos.(v.mode)(v.layout+1,:,:)=reshape(v.variable,1,n,2);
            end
        end
    end
    if fullcheck
        p=nan(50,per,2,m);
        for a=1:numel(weights)
            q=load(weights{a},'ids','weights','key');
            assert(strcmp(q.key,key))
            ix=double(q.ids(:))+1;
            assert(all(isnan(p(ix,:,:,:)),'all') && numel(ix)==numel(unique(ix)))
            p(ix,:,:,:)=q.weights;
        end
        assert(all(isfinite(p),'all'))
    end
    for g=1:50
        b=one(saved.rows,g);
        assert(b.id+1==g)
        if fullcheck
            use=reshape(p(g,:,:,:),per,2,m);
            err(1)=max(err(1),max(abs(reshape(use(1,:,:),2,m)-reshape(b.example,2,m)),[],'all'));
        else
            use=reshape(b.example,1,2,m);
        end
        Z=diffuse(1:n,1:m,:,g);
        u=reshape(geo.folded(g,1:m,:),m,2);
        gain=reshape(geo.gain(g,1:m),1,m);
        sample=zeros(per,8);
        for side=1:2
            if side==1
                r=fixed;s=fixed;
            else
                r=reshape(pos.MRT(g,:,:),n,2);
                s=reshape(pos.ZF(g,:,:),n,2);
            end
            [H,e]=signal(r,u,gain,k,P,Z);
            if side==1
                B=H;t=e;
            else
                [B,t]=signal(s,u,gain,k,P,Z);
            end
            err(2)=max([err(2),e,t]);
            loadings=permute(reshape(use(:,side,:),per,m),[2 3 1]);
            [y,delta]=rates(H,B,loadings);
            err(3:7)=max(err(3:7),delta);
            sample(:,4*side-3:4*side)=y;
            states=states+per;
        end
        err(8)=max(err(8),max(abs(sample(1,:)-b.rates(:)')));
        if fullcheck
            err(9)=max(err(9),max(abs(mean(sample,1)-b.means(:)')));
            err(10)=max(err(10),max(abs(std(sample(:,5:8)-sample(:,1:4))-b.sd(:)')));
        end
    end
end
assert(states==numel(keys)*100*per && all(isfinite(err)))
assert(err(7)<=1e-5 && max(err([1:6 8:10]))<1e-7)
out=struct('cases',numel(keys),'states',states,'errors',err);
end

function [H,e]=signal(r,u,gain,k,P,Z)
m=size(u,1);
n=size(r,1);
A=exp(2i*pi*r*u.').*sqrt(gain);
% Construct the full physical channel in antenna coordinates. V*U'
% maps its line-of-sight term to the positive square root of A'*A.
[U,~,V]=svd(A);
W=blkdiag(V,eye(n-m))*U';
T=W*A;
e=max(norm(T'*T-A'*A,'fro')/(1+norm(A,'fro')^2),norm(W*W'-eye(n),'fro'));
H=(sqrt(k)*A+pagemtimes(W',Z.*sqrt(gain)))*sqrt(P/(k+1));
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
