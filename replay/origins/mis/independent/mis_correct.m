function [z,w,count,scans,accepted]=mis_correct(g,z,a,B,id,J,v,w,limit)
%MIS_CORRECT Recover equal active powers and angular balance by Newton steps.
% Keep offsets and active users frozen in the Newton model. Only a strict
% increase after a new exhaustive offset scan can change the incumbent.
use=find(v>1e-9);
n=numel(use);
p=numel(z);
x=z;
accepted=false;
low=min(a);
scans=0;
count=0;
for k=1:limit
    H=mis_hessian(g,a,B,id,v);
    eta=1e-7*max(1,norm(H,inf));
    V=J(use,:);
    A=[H-eta*eye(p),V.',zeros(p,1);...
        V,1e-10*eye(n),-ones(n,1);...
        zeros(1,p),-ones(1,n),0];
    f=(g.K/g.M^2)*a(use).^2;
    % The unknowns are the angular step, the updated multipliers and
    % the change of the common active response from its minimum.
    step=A\[zeros(p,1);min(f)-f;-1];
    count=k;
    dz=step(1:p);
    mult=step(p+1:p+n);
    if any(~isfinite(step)) || min(mult)<-.01 || max(abs(dz))>.6,break,end
    x=x.*exp(1i*dz);
    v(:)=0;
    v(use)=max(0,mult);
    v=v/sum(v);
    [a,B,~,J]=mis_tangent(g,x,id);
    val=min(mis_scan(g,x));
    scans=scans+1;
    if val>low+1e-14
        z=x;
        low=val;
        w=v.*a;
        w=w/sum(w);
        accepted=true;
    end
    if norm(v.'*J)<1e-8 && range_local(a(use))<1e-9,break,end
end
end

function s=range_local(x)
s=max(x)-min(x);
end
