function result=mis_metric_study(folder)
%MIS_METRIC_STUDY Compare a different correction on the same primary states.
% The continuation file identifies the comparison set only. All input
% phases and weights are read from the original equal-budget runs.
if nargin==0
    folder=fileparts(mfilename('fullpath'));
end
follow=struct2cell(jsondecode(fileread(fullfile(folder,'continued','cases.json'))));
codes=cellfun(@(x) x.code,follow,'UniformOutput',false);
files=dir(fullfile(folder,'states','*.json'));
rows={};
for j=1:numel(files)
    list=struct2cell(jsondecode(fileread(fullfile(folder,'states',files(j).name))));
    for k=1:numel(list)
        q=list{k};
        if ~any(strcmp(q.code,codes)),continue,end
        rows{end+1}=mis_metric(q); %#ok<AGROW>
    end
end
assert(numel(rows)==numel(codes))
result=struct('rows',{rows});
end
