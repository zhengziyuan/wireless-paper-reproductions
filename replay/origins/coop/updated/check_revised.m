function summary=check_revised(root)
%CHECK_REVISED Standalone MATLAB verification of all newly generated states.
if nargin<1
    root=fileparts(mfilename('fullpath'));
end
names={'multi','single'};
for k=1:numel(names)
    name=names{k};
    entries=dir(fullfile(root,'states',[name,'-*.json']));
    files=cellfun(@fullfile,{entries.folder},{entries.name},'UniformOutput',false);
    summary.(name)=check_six('',files);
end
assert(summary.multi.points==120 && summary.multi.methods==960)
assert(summary.single.points==96 && summary.single.methods==192)
end
