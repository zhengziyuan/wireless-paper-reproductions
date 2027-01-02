function report=test_echo_design(root)
%TEST_ECHO_DESIGN Exercise a small subset including the single-slot case.
if nargin==0,root=[];end
ids=[0 41 85 86];
r=echo_design(ids,root,17,26);
again=echo_design(0,root,17,26);
assert(isequal(r{1},again{1}))
assert(r{1}.cursor(3)==1435255311 && r{1}.cursor(4)==782822421)
assert(norm(r{1}.directions(1,:)-[.5 0])<1e-10)
assert(norm(r{1}.directions(3,:)-[0 .5])<1e-10)
assert(norm(r{1}.directions(5,:)-sind(50)*[1 1]/sqrt(2))<1e-10)
assert(norm(r{1}.directions(9,:)-[0 sind(70)])<1e-10)
fields={'single_PRI','archive'};
tests=0;gap=0;
for i=1:numel(r)
    a=r{i};
    for k=1:2
        z=a.designs.(fields{k});
        q=z.solution;
        assert(z.count==17 && q.worst+1e-7>=z.initial_db(end))
        assert(max(abs(q.per_target-10*log10(q.echo./(1+q.interference))))<1e-8)
        assert(q.worst<=q.upper_db+1e-8)
        assert(norm(sum(z.certificate.multipliers)-1)<1e-10)
        assert(all(diff(z.trace(:,2))>=-1e-8))
        assert(z.certificate.passed==(z.certificate.gradient<=1e-5 && z.certificate.slack<=1e-6))
        if a.index==41
            assert(isempty(z.controls) && q.offset_count==1 && all(q.schedule==0))
            assert(q.worst<-10*log10(3))
        elseif a.index==85
            assert(~isempty(z.warmups))
            for j=1:numel(z.warmups),assert(numel(unique(z.warmups{j}.schedule))==21),end
        elseif a.index==86
            assert(abs(q.upper_db-[6.12 26.12359947967775]*[k==1;k==2])<1e-8)
            assert(q.interference==0)
        end
        gap=max(gap,max(z.derivative_error));
        tests=tests+1;
    end
end
assert(tests==8 && gap<2e-5)
report=struct('states',tests,'derivative_error',gap,'deterministic',true);
end
