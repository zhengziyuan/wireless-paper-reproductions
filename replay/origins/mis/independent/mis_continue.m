function q=mis_continue(previous)
%MIS_CONTINUE Extend a stationary or sliding state without new random phases.
g=mis_layout(previous.code);
z=[reshape(previous.phi,[],2);reshape(previous.theta,[],2)]*[1;1i];
assert(numel(z)==g.M+g.N)
opt=mis_options();
limits=[240 720 1440];
base=previous.score;
for j=1:numel(limits)
    % Reinitialize the trust parameter and the user weights at each
    % checkpoint. Preserve the phases and physical problem.
    opt.outer=limits(j);
    [z,c]=mis_polish(g,z,opt);
    now=.01*g.M^2/g.K*c.last;
    pre=.01*g.M^2/g.K*c.first;
    assert(abs(pre-base)<1e-8 && now+1e-8>=base)
    base=now;
    trace{j}=struct('limit',limits(j),'steps',c.steps,'power',now,...
        'gradient',c.gradient,'slack',c.slack,'passed',c.passed,...
        'stop',c.return_reason,'dual_steps',c.dual_steps,'dual_stops',c.dual_stops,...
        'rejects',c.rejected,'systems',c.systems,'scans',c.scans); %#ok<AGROW>
    if c.passed,break,end
end
q=struct('code',previous.code,'first',g.first,'second',g.second,'users',g.K);
q.phi=[real(z(1:g.M)),imag(z(1:g.M))];
q.theta=[real(z(g.M+1:end)),imag(z(g.M+1:end))];
amp=mis_scan(g,z);
q.per_user=.01*amp(g.lift).^2;
q.score=min(q.per_user);
q.previous_pass=previous.certificate.passed;
% The direct evaluator uses screening.best as a feasible lower checkpoint.
% These follow-ups start at the saved state, with no extra screening.
q.screening=struct('best',previous.score,'count',0);
q.stages=trace;
q.certificate=c;
assert(abs(q.score-base)<1e-8)
end
