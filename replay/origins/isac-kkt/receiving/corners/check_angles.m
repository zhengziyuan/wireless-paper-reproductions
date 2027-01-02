function out=check_angles(folder,second)
% Check the physical design for each visibility-region restart.
if nargin<1 || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2,second=false;end
if second
    data='box.json'; records='resolved.csv'; signs='box-contacts.csv'; expected=14;
else
    data='states.json'; records='cases.csv'; signs='contacts.csv'; expected=63;
end
main=fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'isac');
old=path;
keep=onCleanup(@()path(old)); %#ok<NASGU>
addpath(main,'-begin');
cfg=jsondecode(fileread(fullfile(main,'run.json')));
designs=jsondecode(fileread(fullfile(folder,data)));
tab=readtable(fullfile(folder,records),'Delimiter',',','TextType','string');
contacts=readmatrix(fullfile(folder,signs),'Delimiter',',','NumHeaderLines',1);
if isempty(contacts),contacts=zeros(0,9);end
n=height(tab);
assert(n==expected && n==numel(designs) && size(unique([tab.id tab.seed],'rows'),1)==n)
pack.keys={'seed','rate','nmse','utility','inv','overlap','power_error',...
           'modulus','box','w_residual','phase_residual','rotation_residual'};
pack.jobs=cell(n,1);
for j=1:n
    if iscell(designs),q=designs{j};else,q=designs(j);end
    assert(q.id==tab.id(j) && q.seed==tab.seed(j))
    s.id=j;
    c=cfg.settings(q.id+1,:);
    s.config=c;
    m=prod(c(1:2));
    a=q.state;
    w=reshape(a.w(1,:)+1i*a.w(2,:),m+c(3),m).';
    s.w=reshape(w,1,m,m+c(3));
    s.phase=a.phase(1,:)+1i*a.phase(2,:);
    s.angle=a.angles(:)';
    s.records=tab{j,pack.keys};
    pack.jobs{j}=s;
end
report=verify_states({pack},contacts);
assert(report.checked==n && isequal(report.ids,1:n))
assert(max(abs([report.cases.margins]'-tab.cosine))<1e-12);
scores=vertcat(report.cases.means);
assert(max(abs(scores-tab{:,{'rate','nmse','utility'}}),[],'all')<1e-7)
assert(all(scores(:,3)>=tab.before-1e-7))
out=struct('cases',n,'contacts',report.contacts,'maximum_error',report.peak,...
           'rotation_without_signs',report.raw_max);
end
