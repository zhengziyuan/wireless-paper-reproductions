function result=population_support(data,cfg,original)
% Cross-check each deterministic envelope using the native channel moments.
here=fileparts(mfilename('fullpath'));
if nargin<1,data=fullfile(here,'supports.json');end
if nargin<2,cfg=fullfile(here,'..','configuration.json');end
if nargin<3,original=fullfile(here,'..','..','..','..','..','strict','hotspot-satcom');end
p=path;leave=onCleanup(@()path(p));addpath(original,'-begin');
s=rng;restore=onCleanup(@()rng(s));rng(3309957,'twister');
v=jsondecode(fileread(data));w=jsondecode(fileread(cfg));
assert(numel(v.rows)==36 && w.reported.power_w==100 && w.reported.kappa_ground_db==0);
setting={'direct','random','free'};
labels={'expectation','individual_99','simultaneous_95'};
budget=[0 sqrt(99/1000) sqrt(3599/1000)];
peak=zeros(1,5);k=0;bounds=zeros(36,9);
for i=1:numel(v.rows)
    row=v.rows(i);u=row.U;
    w.reported.U=u;w.reported.K=16-u;w.reported.kappa_satellite_db=row.db;
    f=strict_hotspot_geometry(w);m=f.mean_inputs;
    for j=1:3
        for t=1:3
            z=row.(setting{j}).(labels{t});
            a=z.supports;mu=z.mu;
            assert(all(a>=5) && mu>0 && isfinite(mu));
            slope=(1./a-1./a.^2)/mu;
            offset=mu*(100+1e-5)+[1 u-1]*(log(a)-2+2./a);
            A=slope(2)*eye(u)+(slope(1)-slope(2))/u*ones(u);
            assert(norm(A-A','fro')<=1e-12 && all(eig(A)>0));
            [avg,sd]=independent(m,A,row.elements/28000,j);
            answer=(avg+offset+budget(t)*sd)/log(2);
            err=abs([max(abs(slope-z.slope)),offset-z.offset,avg-z.mean,sd-z.sd,answer-z.bound]);
            assert(all(isfinite(err)) && max(err)<1e-8);
            peak=max(peak,err);k=k+1;bounds(i,(j-1)*3+t)=answer;
        end
    end
end
assert(k==324);
result=struct('checks',k,'errors',peak,'values',bounds);
end

function [mu,sigma]=independent(m,A,r,j)
D=m.direct_mean;V=m.direct_variance;
C=m.ground_mean;R=m.ground_variance;
G=m.matrix_mean;L=m.matrix_variance;
mu=real(trace(D'*A*D))+diag(A)'*sum(V,2);
v=0;
for i=1:size(D,2)
    v=v+spread(D(:,i),V(:,i),A);
end
if j==1,sigma=sqrt(v);return;end
n=size(C,2);
cross=0;
for p=1:n
    x=C(:,p);vx=R(:,p);
    y=G(p,:)';vy=L(p,:)';
    xc=real(x'*A*x)+diag(A)'*vx;
    yg=real(y'*y)+sum(vy);
    mu=mu+r^2*xc*yg;
    vc=spread(x,vx,A);
    vg=sum(vy.^2+2*vy.*abs(y).^2);
    v=v+r^4*(vc*vg+vg*xc^2+vc*yg^2);
    B=A*(x*x'+diag(vx))*A;T=y*y'+diag(vy);
    first=real(trace(D'*B*D*T))+real(diag(B)'*V*diag(T));
    assert(first>=-1.e-12);
    if j==2
        v=v+2*r^2*max(0,first);
    else
        cross=cross+2*r*sqrt(max(0,first));
    end
    for q=1:p-1
        c=C(:,q);vc=R(:,q);
        g=G(q,:)';vg=L(q,:)';
        cg=abs(c'*A*x)^2+vc'*abs(A*x).^2+vx'*abs(A*c).^2+vc'*abs(A).^2*vx;
        gg=abs(g'*y)^2+vg'*abs(y).^2+vy'*abs(g).^2+vg'*vy;
        if j==2
            v=v+2*r^4*cg*gg;
        else
            cross=cross+2*r^2*sqrt(cg*gg);
        end
    end
end
mu=mu+cross;sigma=sqrt(v)+cross;
end
function x=spread(m,v,A)
T=diag(v);x=real(trace(A*T*A*T)+2*m'*A*T*A*m);
assert(x>=0);
end
