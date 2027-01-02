function out=check_exchange(folder)
%CHECK_EXCHANGE Compare every eligible offer and rebuild every selected state.
% Scalar replay uses only the archived signal powers and unscaled noise.
% verify_states then recomputes the physical model on the original draws.
home=fileparts(mfilename('fullpath'));
if nargin==0,folder=home;end
base=fullfile(fileparts(fileparts(home)),'isac');
saved=path;
cleanup=onCleanup(@()path(saved)); %#ok<NASGU>
addpath(base,'-begin')
cfg=jsondecode(fileread(fullfile(base,'run.json')));
points=cfg.settings(1:390,:);
assert(isequal(size(points),[390 9]) && all(points(:,9)==0))
q=fullfile(folder,'exchange');
z=group_tables(q,'changed-*.csv');
counts=readtable(fullfile(q,'counts.csv'),'Delimiter',',');
assert(isequal(counts.id,(0:389)') && all(diff(100*z.id+z.seed)>0))
source=group_records(q,'signals-*.json');
extra=group_records(fullfile(fileparts(folder),'extension','states'),'after-*.json');
local=group_records(fullfile(folder,'results'),'group-*.json');
bank=[extra;local];
n=numel(source);
assert(n==2076 && numel(bank)==n && numel(extra)==245)
names={'seed','rate','nmse','utility','inv','overlap','power_error',...
       'modulus','box','w_residual','phase_residual','rotation_residual'};
ix=zeros(n,1); seed=ix; overlap=ix; square=ix; loss=ix;
signal=zeros(n,max(points(:,3)));other=signal;
for j=1:n
    a=source{j};s=bank{j};
    assert(a.label==j-1 && a.id==s.id && a.seed==s.seed)
    ix(j)=a.id+1; seed(j)=a.seed;
    k=points(ix(j),3);
    assert(numel(a.signal)==k && numel(a.interference)==k)
    signal(j,1:k)=a.signal(:).';
    other(j,1:k)=a.interference(:).';
    overlap(j)=min(a.guard,a.overlap);
    square(j)=a.square;
    loss(j)=a.nmse;
end
from=points(ix,:);
watts=10.^((points(:,5)-30)/10);
maxGap=0;maximum=0;
achieved=zeros(390,100);
for i=1:390
    r=points(i,:);
    ids=all(from(:,1:4)==r(1:4),2) & (from(:,8)<0)==(r(8)<0) & ...
        from(:,7)<=r(7) & from(:,8)<=r(8) & from(:,9)==r(9);
    ratio=watts(i)./watts(ix);
    ok=ids & ratio.*overlap>1e-14 & ratio.^2.*square>1e-20;
    assert(sum(ids)==counts.eligible(i) && sum(ok)==counts.admitted(i))
    rate=sum(log2(1+signal./(other+.001./ratio)),2);
    utility=rate-r(6)*loss;
    main=readmatrix(fullfile(fileparts(folder),'selected','results',...
        sprintf('draws-%03d.csv',i-1)),'Delimiter',',','NumHeaderLines',1);
    assert(size(main,1)==100 && all(main(:,1)==i-1) && isequal(main(:,3),(1:100)'))
    assert(max(abs(main(:,4)-r(6)*main(:,5)-main(:,6)))<1e-8)
    prev=main(:,6);
    maximum=max(maximum,max([0;utility(ok)-prev(seed(ok))]));
    best=max(prev,accumarray(seed(ok),utility(ok),[100 1],@max,-Inf));
    selected=prev;
    replace=find(z.id==i-1);
    if ~isempty(replace)
        line=z.label(replace)+1;dest=z.seed(replace);
        assert(all(ok(line)) && all(seed(line)==dest))
        assert(all(ix(line)==z.origin(replace)+1))
        assert(max(abs(z.scale(replace)-ratio(line)))<1e-10)
        assert(max(abs(z.utility(replace)-utility(line)))<1e-7)
        assert(max(abs(z.rate(replace)-rate(line)))<1e-7)
        assert(max(abs(z.nmse(replace)-loss(line)))<1e-7)
        selected(dest)=z.utility(replace);
    end
    assert(numel(replace)==counts.used(i) && min(selected-prev)>-1e-8)
    maxGap=max(maxGap,max(abs(best-selected)));
    achieved(i,:)=selected';
end
assert(maxGap<1e-7)
stats=readtable(fullfile(folder,'summary.csv'),'Delimiter',',');
assert(isequal(stats.id,(0:389)') && max(abs(stats.final_utility-mean(achieved,2)))<1e-8)
contacts=zeros(0,9);
parts=dir(fullfile(folder,'checks','contacts-*.csv'));
for g=1:numel(parts)
    signs=readmatrix(fullfile(parts(g).folder,parts(g).name),'Delimiter',',','NumHeaderLines',1);
    if ~isempty(signs),contacts=[contacts;signs];end %#ok<AGROW>
end
mapped=zeros(0,9);
pack.keys=names; pack.jobs=cell(height(z),1);
for j=1:height(z)
    p=bank{z.label(j)+1}; state=p.state;
    c=points(z.id(j)+1,:);m=prod(c(1:2));
    s.id=j;
    s.config=c;
    w=reshape(state.w(1,:)+1i*state.w(2,:),m+c(3),m).';
    s.w=reshape(sqrt(z.scale(j))*w,1,m,m+c(3));
    s.phase=state.phase(1,:)+1i*state.phase(2,:);
    s.angle=state.angles(:)';
    s.records=zeros(1,numel(names));
    for h=1:numel(names),s.records(h)=z.(names{h})(j);end
    pack.jobs{j}=s;
    if z.label(j)>=245
        ref=2*(z.label(j)-245)+2;
        a=contacts(contacts(:,1)==ref,:);
        if ~isempty(a)
            assert(all(a(:,2)==p.seed))
            a(:,1)=j;
            mapped=[mapped;a]; %#ok<AGROW>
        end
    end
end
report=verify_states({pack},mapped);
assert(report.count==height(z) && report.checked==height(z))
assert(max(abs([report.cases.margins]'-z.cosine))<1e-12)
out=struct('settings',390,'samples',39000,'candidates',n,'offers',sum(counts.eligible),...
           'admitted',sum(counts.admitted),'selected',height(z),'gain',maximum,...
           'selection_error',maxGap,'physical_errors',report.peak,'contacts',report.contacts);
end

function records=group_records(home,pattern)
list=dir(fullfile(home,pattern));
[~,order]=sort({list.name});
records=cell(0,1);
for k=order(:)'
    r=jsondecode(fileread(fullfile(home,list(k).name)));
    for j=1:numel(r)
        if iscell(r),a=r{j};else,a=r(j);end
        records{end+1,1}=a; %#ok<AGROW>
    end
end
end

function z=group_tables(home,pattern)
files=dir(fullfile(home,pattern));
[~,order]=sort({files.name});
blocks=cell(numel(files),1);
for j=1:numel(files)
    blocks{j}=readtable(fullfile(home,files(order(j)).name),'Delimiter',',','TextType','string');
end
z=vertcat(blocks{:});
end
