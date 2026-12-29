function results = check_cooperative()
% Check each scalar from per-user SINR and each conditional transfer.
% No access to an optimizer, author code or historical computer is needed.
root = fileparts(mfilename('fullpath'));
archive = jsondecode(fileread(fullfile(root,'per-user.json')));
paper = jsondecode(fileread(fullfile(root,'journal.json')));
data = readcell(fullfile(root,'comparison.csv'));
assert(size(data,1)==1129 && size(data,2)==15);
assert(isequal(data(1,10:15),{'python','python_minus_reading','matlab','matlab_minus_reading','matlab_minus_python','eps_step'}));
ref = containers.Map('KeyType','char','ValueType','double');
for i=1:numel(paper.ordinates)
    a=paper.ordinates(i);
    ref(tag(a.figure,a.method,a.ordinal))=i;
end
assert(ref.Count==1128 && numel(archive.rows)==1128);
lanes={'python','matlab'};
maxGap=zeros(11,3);
maxError=0;
within=[0 0];
count=0;
for i=1:1128
    a=archive.rows(i);
    k=a.figure;
    q=ref(tag(k,a.method,a.ordinal));
    obs=paper.ordinates(q);
    entry=data(i+1,:);
    assert(entry{1}==k && strcmp(entry{2},a.method) && entry{3}==a.ordinal);
    u=2+4*ismember(k,[4,5]);
    assert(entry{5}==u && strcmp(entry{8},obs.read_as));
    maxError=max([maxError,abs(entry{4}-obs.x),abs(entry{7}-obs.reading)]);
    values=zeros(1,2);
    for t=1:2
        v=a.(lanes{t});
        assert(numel(v)==u && all(isfinite(v) & v>=0));
        if k==12
            y=sum(log1p(v))/log(2);
        else
            y=min(v);
        end
        values(t)=y;
        maxError=max([maxError,abs(y-entry{8+2*t}),abs(y-obs.reading-entry{9+2*t})]);
        if u==6
            if k==4
                step=0.014/421;
            else
                step=0.0045/419;
            end
            maxError=max([maxError,abs(step-entry{15}),abs(entry{9}-a.eps)]);
            within(t)=within(t)+(abs(y-a.eps)<=step);
        end
        count=count+1;
    end
    diffs=[values-obs.reading,values(2)-values(1)];
    maxError=max(maxError,abs(diffs(3)-entry{14}));
    maxGap(k-1,:)=max(maxGap(k-1,:),abs(diffs));
end
conditional=readcell(fullfile(root,'conditional-msc.csv'));
assert(size(conditional,1)==49 && size(conditional,2)==15);
for i=2:49
    r=conditional(i,:);
    matches=find([archive.rows.figure]==r{1} & strcmp({archive.rows.method},r{2}) & [archive.rows.ordinal]==r{3});
    assert(isscalar(matches) && (r{1}==4 || r{1}==5));
    src=archive.rows(matches);
    for t=1:2
        v=src.(lanes{t});
        col=8+4*(t-1);
        maxError=max([maxError,abs(min(v)-r{col}),abs(sum(log1p(v))/log(2)-r{col+1})]);
    end
end
diagnostic=readcell(fullfile(root,'joint-diagnostic.csv'));
assert(size(diagnostic,1)==97 && size(diagnostic,2)==8);
for i=2:97
    r=diagnostic(i,:);
    lo=log1p(r{3})/log(2);
    maxError=max([maxError,abs(r{4}/lo-r{5}),abs(r{4}-6*lo-r{8})]);
end
timing=readcell(fullfile(root,'historical-timing.csv'));
assert(size(timing,1)==19 && numel(paper.timings)==18);
for i=1:18
    bar=paper.timings(i);
    r=timing(i+1,:);
    assert(strcmp(r{1},bar.method) && isequal([r{2:4}],[bar.M,bar.N,bar.J]));
    maxError=max([maxError,abs(r{5}-bar.total_seconds),abs(r{6}-bar.cpu_seconds)]);
end
assert(count==2256 && all(within==17) && maxError<5e-11);
results=struct('runtime',version,'values',count,'max_table_discrepancy',maxError,...
    'within_one_eps_step',within,'maxima',maxGap,'conditional_scalars',192,...
    'joint_pairs',96,'historical_bar_readings',36,'original_timing_reproduced',false,...
    'new_solves',0,'paper_pass',false);
end

function s = tag(k,name,n)
s=sprintf('%d/%s/%d',k,name,n);
end
