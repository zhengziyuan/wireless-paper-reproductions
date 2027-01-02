function n=fresh_sweeps_native(directory,first,stop,root)
%FRESH_SWEEPS_NATIVE Two independent 6000-start passes at every geometry.
% The interval [first,stop) is zero-based. Days or machines can differ.
src=fileparts(fileparts(mfilename('fullpath')));
restore=path;
cleanup=onCleanup(@() path(restore));
addpath(fullfile(src,'native'),'-begin')
if nargin<4,root=[];end
if nargin<2,first=0;end
if nargin<3,stop=150;end
assert(0<=first && first<stop && stop<=150 && mod(first,1)==0 && mod(stop,1)==0)
plan=jsondecode(fileread(fullfile(directory,'plan.json')));
assert(strcmp(plan.study,'echo') && plan.count==6000 && numel(plan.points)==150)
out=fullfile(directory,'exchange');
if ~isfolder(out),mkdir(out);end
for i=first:stop-1
    file=fullfile(out,sprintf('echo-%03d.json',i));
    if isfile(file)
        record=jsondecode(fileread(file));
    else
        z=echo_design(i,root,6000,1350);
        record=z{1};
        fid=fopen(file,'w','n','UTF-8');
        assert(fid>=0)
        closeFile=onCleanup(@()fclose(fid));
        fprintf(fid,'%s\n',jsonencode(record));
        clear closeFile
    end
    assert(record.index==i && record.n_starts==6000 && record.max_steps==1350)
    expected=plan.points(i+1);
    assert(isequal(record.scene.ms1(:),expected.ms1(:)) && ...
           isequal(record.scene.ms2(:),expected.ms2(:)) && ...
           record.scene.Kphi==expected.Kphi && record.scene.Ktheta==expected.Ktheta && ...
           record.scene.power_dbm==expected.power_dbm)
    fprintf('Completed case %d\n',i)
end
n=stop-first;
end
