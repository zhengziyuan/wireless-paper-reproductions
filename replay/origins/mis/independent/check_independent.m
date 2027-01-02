function out=check_independent(config,replay)
%CHECK_INDEPENDENT Check saved phases and derivatives across the entire grid.
% Add the parent MIS directory to the MATLAB path before calling this function.
% Pass true as the second argument for two additional fresh optimizations.
if nargin<2,replay=false;end
if nargin<1 || isempty(config)
    keys=mis_keys();
else
    keys=mis_keys(config);
end
folder=fullfile(fileparts(mfilename('fullpath')),'states');
out=check_communication(folder);
out.continued=check_communication(fullfile(fileparts(folder),'continued'));
out.metric=check_communication(fullfile(fileparts(folder),'metric'));
assert(out.metric.items==out.continued.items)
assert(out.items==859)
out.bounds=mis_bounds();
out.bootstrap=mis_prefix_test();
maxima=zeros(1,6);
count=0;
bank=containers.Map('KeyType','char','ValueType','any');
labels=fieldnames(keys);
for i=1:numel(labels)
    list=keys.(labels{i});
    files=dir(fullfile(folder,[labels{i},'-*.json']));
    expected=numel(list);
    seen=0;
    for j=1:numel(files)
        block=jsondecode(fileread(fullfile(folder,files(j).name)));
        values=struct2cell(block);
        for k=1:numel(values)
            q=values{k};
            seen=seen+1;
            assert(strcmp(q.code,list{seen}) && ~isKey(bank,q.code))
            bank(q.code)=q;
            check=mis_probes(q.code);
            maxima=max(maxima,check.max_errors);
            count=count+1;
        end
    end
    assert(expected==seen)
end
assert(count==out.items)
out.probe_maxima=maxima;
out.probe_count=count;
if replay
    ids={'1x2-1x1-4','10x10-2x1-32'};
    for i=1:numel(ids)
        q=mis_case(ids{i});
        previous=bank(q.code);
        assert(q.score+1e-8>=q.screening.fixed)
        out.replay(i)=struct('code',q.code,'score',q.score,...
            'difference',q.score-previous.score,'same_start',previous.selected==q.selected,...
            'passed',q.certificate.passed);
    end
end
end
