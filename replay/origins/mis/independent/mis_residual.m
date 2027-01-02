function out=mis_residual(g,z,w)
%MIS_RESIDUAL Explicit angular stationarity test at the selected offsets.
[a,~,id,J]=mis_tangent(g,z);
f=(g.K/g.M^2)*a.^2;
q=f-min(f);
if nargin<3
    w=zeros(g.L,1);
    [~,i]=min(f);
    w(i)=1;
else
    % Convert the amplitude dual to weights for squared amplitudes.
    w=w./max(a,1e-14);
    w=w/sum(w);
end
r=norm(w.'*J);
s=w.'*q;
source='amplitude';
if r>1e-5 || s>1e-6
    % A last accepted phase update can make the previous dual stale.
    % One candidate uses a strict active window. Three others minimize
    % a scaled joint norm on the entire simplex. All are checked against
    % the very same gradient and complementarity thresholds.
    mask=find(q<=1e-6);
    pool=zeros(g.L,4);
    pool(mask,1)=mixture(J(mask,:));
    scales=[3 10 30];
    names={'active','joint3','joint10','joint30'};
    for j=1:3
        pool(:,j+1)=mixture([J,scales(j)*q]);
    end
    for j=1:size(pool,2)
        v=pool(:,j);
        nr=norm(v.'*J);
        ns=v.'*q;
        if max(nr,10*ns)<max(r,10*s)
            w=v;
            r=nr;
            s=ns;
            source=names{j};
        end
    end
end
full=zeros(g.K,1);
full(1:g.L)=w;
out=struct('gradient',r,'slack',s,'passed',r<=1e-5 && s<=1e-6,...
    'weight_source',source,'multipliers',full,'schedule',id(g.lift)-1,'last',min(f));
end

function w=mixture(V)
% Minimum-norm point by sequential support adjustments.
n=size(V,1);
H=V*V.';
T=H+1e-14*max(1,max(diag(H)))*eye(n);
w=ones(n,1)/n;
for it=1:4*n+8
    I=find(w>0);
    y=T(I,I)\ones(numel(I),1);
    y=y/sum(y);
    if min(y)<-1e-12
        step=y-w(I);
        bad=step<0;
        ww=w(I);
        w(I)=ww+min(-ww(bad)./step(bad))*step;
        w(w<1e-13)=0;
        w=w/sum(w);
        continue
    end
    w(:)=0;
    w(I)=max(0,y);
    w=w/sum(w);
    s=T*w;
    [m,j]=min(s);
    if w.'*s-m<=1e-13 || w(j)>0,break,end
    t=min(1,(w.'*s-m)/(T(j,j)+w.'*s-2*m));
    w=(1-t)*w;
    w(j)=w(j)+t;
end
end
