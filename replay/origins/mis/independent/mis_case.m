function q=mis_case(code,fixed,opt)
%MIS_CASE Solve one scheduled max-min downlink from its array dimensions.
% Example: q=mis_case('8x8-4x4-8')
if nargin<3,opt=mis_options();end
g=mis_layout(code);
g.seed=g.seed+opt.seed_offset;
if g.N && (nargin<2 || isempty(fixed))
    baseline=sprintf('%dx%d-0x0-%d',g.first(1),g.first(2),g.K);
    fixed=mis_case(baseline,[],opt);
end
[pool,screen]=mis_screen(g,opt);
starts=screen.shortlist;
if g.N
    assert(all(g.first==fixed.first(:)') && g.K==fixed.users && prod(fixed.second)==0)
    pool(:,end+1)=[reshape(fixed.phi,[],2)*[1;1i];ones(g.N,1)];
    starts(end+1)=-1;
    screen.fixed=fixed.score;
end
top=-inf;
for j=1:size(pool,2)
    [z,r]=mis_polish(g,pool(:,j),opt);
    trace(j)=struct('start',starts(j),'first',r.first,'score',r.last*(.01*g.M^2/g.K),...
        'steps',r.steps,'reason',r.return_reason,'gradient',r.gradient,...
        'slack',r.slack,'passed',r.passed,'scans',r.scans,'dual_steps',r.dual_steps,...
        'inner_stops',r.dual_stops,'proposals',r.proposals,...
        'corrections',r.corrections,'systems',r.systems,'rejected',r.rejected,...
        'max_inner_gap',r.max_inner_gap); %#ok<AGROW>
    if r.last>top
        best=z;
        top=r.last;
        cert=r;
        selected=starts(j);
    end
end
q=struct('code',code,'first',g.first,'second',g.second,'users',g.K);
q.phi=[real(best(1:g.M)),imag(best(1:g.M))];
q.theta=[real(best(g.M+1:end)),imag(best(g.M+1:end))];
[amp,id]=mis_scan(g,best);
q.per_user=.01*amp(g.lift).^2;
q.score=min(q.per_user);
q.selected=selected;
q.screening=screen;
q.refinement=trace;
q.certificate=cert;
assert(all(id(g.lift)==cert.schedule+1))
assert(abs(q.score-.01*top*g.M^2/g.K)<1e-8 && q.score+1e-8>=screen.best)
assert(q.score<=.01*g.M^2+1e-8 && max(abs(abs(best)-1))<1e-12)
if g.N,assert(q.score+1e-8>=fixed.score),end
end
