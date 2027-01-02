function result=mis_continuations(folder)
%MIS_CONTINUATIONS Follow all failed balance tests plus eight passing controls.
if nargin==0
    folder=fullfile(fileparts(mfilename('fullpath')),'states');
end
labels={'fixed','users','splits','map'};
rows={};
for i=1:numel(labels)
    files=dir(fullfile(folder,[labels{i},'-*.json']));
    list=cell(0,1);
    for j=1:numel(files)
        block=jsondecode(fileread(fullfile(folder,files(j).name)));
        list=[list;struct2cell(block)]; %#ok<AGROW>
    end
    passed=cellfun(@(x) x.certificate.passed,list);
    select=~passed;
    assert(nnz(passed)>=2)
    select(find(passed,1,'first'))=true;
    select(find(passed,1,'last'))=true;
    for j=find(select(:))'
        q=mis_continue(list{j});
        rows{end+1}=q; %#ok<AGROW>
    end
end
result=struct('rows',{rows});
end
