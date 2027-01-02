function rows=extra_checks(folder,output)
% Recheck the eight passing controls from the independent curvature study.
% No diagram, comparison reference or external state is read.
home=fileparts(fileparts(mfilename('fullpath')));
old=path;
cleanup=onCleanup(@()path(old)); %#ok<NASGU>
addpath(fullfile(home,'independent'),'-begin')
checks={'10x10-10x8-32','1x2-0x0-4','1x2-1x1-4','6x6-0x0-32',...
        '6x6-1x1-8','7x12-6x10-32','8x7-2x4-8','8x8-2x2-16'};
plan=jsondecode(fileread(fullfile(folder,'plan.json')));
assert(plan.starts==6000 && ~plan.patterns_only)
rows=cell(1,numel(checks));
for group={'fixed','users','splits','map'}
    kind=group{1};
    list=plan.keys.(kind);
    for j=1:numel(checks)
        pos=find(strcmp(list,checks{j}));
        if isempty(pos),continue,end
        assert(isscalar(pos) && isempty(rows{j}))
        first=6*floor((pos-1)/6);
        file=fullfile(folder,'exchange',sprintf('%s-%03d.json',kind,first));
        report=jsondecode(fileread(file));
        assert(report.first==first && strcmp(report.group,kind))
        if iscell(report.rows),s=report.rows{pos-first};else,s=report.rows(pos-first);end
        assert(strcmp(s.code,checks{j}) && s.certificate.passed)
        z=mis_metric(s);
        assert(z.certificate.passed && z.steps==1 && z.accepted==0)
        assert(abs(z.score-s.score)<1e-12)
        rows{j}=z;
    end
end
assert(all(~cellfun(@isempty,rows)))
if nargin>1
    assert(~isfile(output) && ~isfolder(output),'Choose a new output file')
    [fid,why]=fopen(output,'w','n','UTF-8');
    assert(fid>=0,why)
    close=onCleanup(@()fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%s\n',jsonencode(rows));
end
end
