function result=mis_metric(previous)
%MIS_METRIC Independent local step from a selected primary endpoint.
% Use the absolute weighted Hessian to scale an angular trust-region step.
g=mis_layout(previous.code);
z=[reshape(previous.phi,[],2);reshape(previous.theta,[],2)]*[1;1i];
w=previous.certificate.multipliers(1:g.L);
w=w(:)/sum(w);
rho=1e-3;
reason='budget';
accepted=0;
solves=0;
inner=0;
calls=0;
worst=0;
failed=0;
for it=1:240
    [a,B,id,J]=mis_tangent(g,z);
    f=(g.K/g.M^2)*a.^2;
    slack=f-min(f);
    if norm(w.'*J)<=1e-5 && w.'*slack<=1e-6
        reason='tolerance';
        break
    end
    H=mis_hessian(g,a,B,id,w);
    [V,d]=eig((H+H.')/2,'vector');
    d=max(abs(d),rho*max(.01,max(abs(d))));
    W=V*((V.'*J.')./d);
    Q=J*W;
    [u,gap,steps]=dual_model((Q+Q.')/2,slack,w);
    inner=inner+steps;
    solves=solves+1;
    worst=max(worst,gap);
    failed=failed+(gap>1e-10);
    w=u;
    if norm(w.'*J)<=1e-5 && w.'*slack<=1e-6
        reason='tolerance';
        break
    end
    p=W*w;
    alpha=min(1,.35/max(1e-15,max(abs(p))));
    high=min(f);
    y=z;
    weights=w;
    % Model each user separately. Two offset-preserving corrections
    % equalize the active powers using the observed nonlinear remainder.
    for m=1:3
        t=min(alpha,.40/max(1e-15,max(abs(p))));
        x=z.*exp(1i*t*p);
        value=(g.K/g.M^2)*min(mis_scan(g,x))^2;
        calls=calls+1;
        if value>high+2e-14
            y=x;
            high=value;
            weights=u;
        end
        if m==3,break,end
        amp=mis_tangent(g,x,id);
        actual=(g.K/g.M^2)*amp.^2;
        correction=(actual-f)/t-J*p;
        [u,gap,steps]=dual_model((Q+Q.')/2,slack/t+correction,u);
        inner=inner+steps;
        solves=solves+1;
        worst=max(worst,gap);
        failed=failed+(gap>1e-10);
        p=W*u;
    end
    if high<=min(f)
        p=W*w;
        for j=1:12
            x=z.*exp(1i*(alpha*2^-j)*p);
            value=(g.K/g.M^2)*min(mis_scan(g,x))^2;
            calls=calls+1;
            if value>min(f)+2e-14
                y=x;
                high=value;
                break
            end
        end
        if high<=min(f) && rho>=10
            reason='no_increase';
            break
        end
        rho=min(10,rho*3);
    else
        rho=max(1e-5,rho*.6);
    end
    accepted=accepted+(high>min(f));
    w=weights;
    z=y;
end
amp=mis_scan(g,z);
c=mis_residual(g,z,w.*amp);
result=struct('first',g.first,'second',g.second,'users',g.K,'code',previous.code,...
    'certificate',c,'steps',it,'accepted',accepted,'reason',reason,'dual_solves',solves,...
    'dual_steps',inner,'missed_gaps',failed,'max_gap',worst,'trial_scans',calls);
result.phi=[real(z(1:g.M)),imag(z(1:g.M))];
result.theta=[real(z(g.M+1:end)),imag(z(g.M+1:end))];
result.per_user=.01*amp(g.lift).^2;
result.score=min(result.per_user);
result.screening=struct('count',0,'best',previous.score);
assert(result.score+1e-8>=previous.score)
end

function [w,gap,it]=dual_model(Q,f,w)
% A convex quadratic over simplex weights. Add the worst vertex, then
% solve for the face minimum with a positivity-limited Newton step.
n=numel(w);
I=eye(n);
limit=4*n+16;
reg=1e-12*max(1,max(diag(Q)));
for it=1:limit
    grad=f+Q*w;
    [lo,j]=min(grad);
    gap=w.'*grad-lo;
    if gap<1e-12 || it==limit,break,end
    set=find(w>0);
    new=w(j)==0;
    if new,set(end+1)=j;end %#ok<AGROW>
    r=numel(set);
    M=[Q(set,set)+reg*eye(r),ones(r,1);ones(1,r),0];
    d=M\[-(grad(set)-grad(set(1)));0];
    v=zeros(n,1);
    v(set)=d(1:r);
    t=1;
    if (new && v(j)<=0) || v.'*(grad-lo)>=0
        v=I(:,j)-w;
        t=min(1,gap/max(realmin,v.'*Q*v));
    end
    blocked=v<0;
    t=min([t;-w(blocked)./v(blocked)]);
    w=w+t*v;
    w(w<1e-13)=0;
    w=w/sum(w);
end
end
