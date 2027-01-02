function [z,rec]=mis_polish(g,z,opt)
%MIS_POLISH Joint phase support updates with true scheduled-value acceptance.
first=min(mis_scan(g,z));
w=ones(g.L,1)/g.L;
tau=.8;
reason='outer_budget';
calls=1; rejected=0; dual_steps=0; incomplete=0;
worst=0;
systems=0; proposals=0; corrections=0;
last_dual=0;
for it=1:opt.outer
    [a,B,id,J]=mis_tangent(g,z);
    low=min(a);
    [y,w,gap,count,lower,why]=mis_dual(B,a,tau,w,opt.inner,1e-10*g.M);
    dual_steps=dual_steps+count;
    incomplete=incomplete+double(why~=0);
    worst=max(worst,gap);
    last_dual=gap;
    v=w./max(a,1e-14);
    v=v/sum(v);
    residual=norm(v.'*J);
    slack=(g.K/g.M^2)*(v.'*(a.^2-low^2));
    if residual<=1e-5 && slack<=1e-6
        reason='tolerance';
        break
    end
    if opt.corrector && mod(it,12)==0 && residual<.03 && slack<1e-3
        [z,w,used,checks,ok]=mis_correct(g,z,a,B,id,J,v,w,opt.corrector);
        proposals=proposals+1;
        systems=systems+used;
        calls=calls+checks;
        if ok
            corrections=corrections+1;
            continue
        end
    end
    t=1;
    for b=0:9
        if b==0
            candidate=z.*y;
        else
            t=t/2;
            candidate=z.*exp(1i*t*angle(y));
        end
        value=min(mis_scan(g,candidate));
        calls=calls+1;
        if value>low+max(1e-14,.015*t*(lower-low))
            z=candidate;
            break
        end
        rejected=rejected+1;
    end
    if b==9 && value<=low+max(1e-14,.015*t*(lower-low))
        if tau>=1.2
            reason='no_increase';
            break
        end
        tau=1.3;
    elseif b>0
        tau=min(1.5,tau*2);
    else
        tau=max(.025,tau*.78);
    end
end
rec=mis_residual(g,z,w);
rec.first=(g.K/g.M^2)*first^2;
rec.steps=it;
rec.scans=calls+it+1;
rec.rejected=rejected;
rec.proposals=proposals;
rec.corrections=corrections;
rec.systems=systems;
rec.dual_steps=dual_steps;
rec.dual_stops=incomplete;
rec.max_inner_gap=worst;
rec.last_inner_gap=last_dual;
rec.return_reason=reason;
assert(rec.last>=rec.first-1e-10)
end
