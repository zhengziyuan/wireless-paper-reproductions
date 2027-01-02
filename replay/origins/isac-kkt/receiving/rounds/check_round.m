function out=check_round(index,root)
%CHECK_ROUND Re-evaluate every promotion on the physical receiving channel.
% The input label identifies the complete precoder, RIS and rotation tuple.
home=fileparts(mfilename('fullpath'));
if nargin<1,index=1;end
if nargin<2,root=home;end
primary=fullfile(fileparts(fileparts(fileparts(home))),'isac');
old=path;
cleaner=onCleanup(@()path(old)); %#ok<NASGU>
addpath(primary,'-begin')
settings=jsondecode(fileread(fullfile(primary,'run.json')));
points=settings.settings(1:390,:);
path0=fullfile(root,sprintf('round-%02d',index));
stats=jsondecode(fileread(fullfile(path0,'statistics.json')));
tab=readtable(fullfile(path0,'updates.csv'),'Delimiter',',','TextType','string');
contacts=readmatrix(fullfile(path0,'contacts.csv'),'Delimiter',',','NumHeaderLines',1);
if isempty(contacts),contacts=zeros(0,9);end
names={'seed','rate','nmse','utility','inv','overlap','power_error',...
       'modulus','box','w_residual','phase_residual','rotation_residual'};
bank=cell(stats.scheduled,1);
for j=0:ceil(stats.scheduled/40)-1
    part=jsondecode(fileread(fullfile(path0,sprintf('trial-%03d.json',j))));
    assert(numel(part)==min(40,numel(bank)-40*j))
    for k=1:numel(part)
        if iscell(part),v=part{k};else,v=part(k);end
        bank{40*j+k}=v;
    end
end
n=height(tab);
assert(n>0 && n==stats.selected && stats.round==index)
assert(size(unique([tab.id tab.seed],'rows'),1)==n)
pack.keys=names;
pack.jobs=cell(n,1);
ref=zeros(n,11);
for j=1:n
    q=bank{tab.label(j)+1};
    assert(q.id==tab.origin(j) && q.seed==tab.seed(j))
    c=points(tab.id(j)+1,:);
    src=points(q.id+1,:);
    assert(all(src(1:4)==c(1:4)) && (src(8)<0)==(c(8)<0) && all(src(7:8)<=c(7:8)) && src(9)==c(9))
    ratio=10^((c(5)-src(5))/10);
    assert(abs(tab.scale(j)-ratio)<1e-10)
    m=prod(c(1:2));
    a=q.state;
    w=reshape(a.w(1,:)+1i*a.w(2,:),m+c(3),m).';
    s.id=j;
    s.config=c;
    s.w=reshape(sqrt(tab.scale(j))*w,1,m,m+c(3));
    s.phase=a.phase(1,:)+1i*a.phase(2,:);
    s.angle=a.angles(:)';
    for r=1:11,ref(j,r)=tab.(names{r+1})(j);end
    s.records=[q.seed ref(j,:)];
    pack.jobs{j}=s;
end
report=verify_states({pack},contacts);
assert(report.count==n && report.checked==n && isequal(report.ids,1:n))
assert(max(abs([report.cases.margins]'-tab.cosine))<1e-12)
scores=vertcat(report.cases.means);
assert(max(abs(scores-ref(:,1:3)),[],'all')<1e-7)
out=struct('index',index,'cases',n,'contacts',report.contacts,...
    'maximum_error',report.peak,'rotation_without_signs',report.raw_max,...
    'incoming',nnz(tab.id~=tab.origin));
end
