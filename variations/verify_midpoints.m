function stats=verify_midpoints(folder)
%VERIFY_MIDPOINTS Rebuild the channels and all available control states.
% From the repository or standalone package, addpath('variations')
% then verify_midpoints('scan') for the output of midpoints.py.
if nargin==0,folder=fullfile(fileparts(mfilename('fullpath')),'scan');end
T=readtable(fullfile(folder,'midpoints.csv'),'TextType','string');
assert(height(T)==11)
count=0;failed=0;peak=zeros(1,4); starts=0;
classified=zeros(1,3);
for i=1:11
    point=(10*i+5)/1000;
    assert(T.cap(i)==point)
    root=fullfile(folder,sprintf('x%03d',10*i+5));
    for j=1:2
        if j==1
            p=fullfile(root,'neighbors');
            expected=[i/100,point,(i+1)/100];
        else
            p=fullfile(root,'at_target');
            expected=point;
        end
        report=verify_variations(p);
        r=report.coop;
        count=count+r.points;
        failed=failed+r.failed_retunings;
        peak=max(peak,r.max_error);
        a=jsondecode(fileread(fullfile(p,'coop.json')));
        assert(isequal(a.values(:),expected(:)) && numel(a.payload.rows)==numel(expected))
        assert(a.payload.evidence.starts*numel(expected)==9)
        for k=1:numel(expected)
            f=a.payload.rows(k);
            assert(numel(f.details.trials)==a.payload.evidence.starts)
            starts=starts+numel(f.details.trials);
        end
        if j==1
            b=a.payload.rows(2);
            assert(b.origins==T.borrowed_from(i) && strcmp(b.details.selected,T.choice(i)))
            check=b.details.choices;
            if iscell(check),check=check{1};else,check=check(1);end
            gap=b.best-check.upper;
            assert(abs(gap-T.above_bound_3(i))<1e-11)
        else
            c=a.payload.rows(1);
            assert(c.direct==c.best)
            for k=1:3
                assert(isequaln(c.details.trials(k),b.details.trials(k)))
            end
            gap=b.best-c.details.choices(1).upper;
            assert(abs(gap-T.above_bound_9(i))<1e-11)
        end
    end
    delta=b.best-c.direct;
    assert(max(abs([b.direct,b.best,c.direct,b.best-b.direct,delta]-...
        [T.direct3(i),T.neighbors(i),T.direct9(i),T.gain_over_3(i),T.gain_over_9(i)]))<1e-11)
    tol=1e-5*max([1,b.best,c.direct]);
    assert(abs(T.tolerance(i)-tol)<1e-13)
    % Covers errors in both minima and a possible change of the tolerance.
    assert(abs(abs(delta)-tol) > (2+1e-5)*peak(1))
    if delta>tol,idx=1;elseif delta < -tol,idx=2;else,idx=3;end
    labels=["reuse","direct","close"];
    assert(strcmp(labels(idx),T.outcome(i)))
    classified(idx)=classified(idx)+1;
end
assert(count+failed==220 && starts==198)
stats=struct('max_errors',peak,'checked_controls',count,'starts',starts,...
    'failures',failed,'neighbor_wins',classified(1),'direct_wins',classified(2),...
    'within_resolution',classified(3));
end
