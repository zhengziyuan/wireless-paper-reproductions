function q=face_projection(N,g,b)
%FACE_PROJECTION Project a three-coordinate derivative onto a cone of normals.
% Column j is an outward normal. b(j) is its nonnegative distance numerator.
% Enumerate independent supports. A minimizer always has one of size <=3.
% Report the range of slack prices for numerically coincident projections.
g=g(:);
b=b(:);
n=size(N,2);
assert(isequal(size(N),[3 n]) && numel(b)==n && all(b>=0) && all(isfinite(N(:))))
if n==0
    q=struct('norm',norm(g),'multiplier',zeros(0,1),'charge',0,'maxVertex',0,...
        'cycle',0,'vertices',1,'dualError',0,'orthoError',0);
    return;
end
len=sqrt(sum(N.^2,1))';
keep=find(len>0);
A=N(:,keep)./len(keep)';
s=b(keep)./len(keep);
m=numel(keep);
limit=1+m+m*(m-1)/2+m*(m-1)*(m-2)/6;
prices=zeros(m,limit);
count=1;
cycle=any(b(len==0)>0);
for k=1:min(4,m)
    family=nchoosek(1:m,k);
    for j=1:size(family,1)
        idx=family(j,:);
        B=A(:,idx);
        if k<=3
            [U,T,V]=svd(B,'econ');
            if T(k,k)>2e-13
                a=V*((U'*g)./diag(T));
                if min(a)>=-4e-13*max(1,norm(g))
                    count=count+1;
                    prices(idx,count)=max(0,a);
                end
            end
        end
        % A recession direction has C*x=e4 after sum(x)=1. If its
        % slack charge is positive, there is no finite maximum charge.
        if ~cycle && k>=2
            C=[B;ones(1,k)];
            [U,T,V]=svd(C,'econ');
            if T(k,k)>2e-13
                x=V*(U(4,:)'./diag(T));
                if min(x)>=0 && norm(C*x-[0;0;0;1])<=1e-13 && x'*s(idx)>0
                    cycle=true;
                end
            end
        end
    end
end
prices=prices(:,1:count);
r=g-A*prices;
[~,i]=min(sum(r.^2,1));
same=find(max(abs(r-r(:,i)),[],1)<=2e-12*max(1,norm(g)));
charges=s'*prices(:,same);
[~,h]=min(charges);
j=same(h);
v=zeros(n,1);
v(keep)=prices(:,j)./len(keep);
res=g-N*v;
q.norm=norm(res);
q.multiplier=v;
q.charge=b'*v;
q.maxVertex=max(charges);
q.cycle=double(cycle);
q.vertices=numel(same);
q.dualError=max([0;A'*res])/max(1,norm(g));
q.orthoError=abs((N*v)'*res)/max(1,g'*g);
assert(all(v>=0) && q.dualError<1e-7 && q.orthoError<1e-7,'cone projection check')
end
