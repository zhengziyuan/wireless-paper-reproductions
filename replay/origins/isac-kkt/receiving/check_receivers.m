function result=check_receivers(first,stop,folder)
%CHECK_RECEIVERS Score the complex controls on the destination channels.
% Call with no arguments for all paired states or with one interval such as
% check_receivers(0,8). Indices refer to the groups in starts and results.
home=fileparts(mfilename('fullpath'));
if nargin<1,first=0;end
if nargin<2,stop=46;end
if nargin<3,folder=home;end
assert(ismember(first,0:8:40) && ismember(stop,[8:8:40 46]) && first<stop)
base=fullfile(fileparts(fileparts(home)),'isac');
saved=path;
cleanup=onCleanup(@()path(saved)); %#ok<NASGU>
addpath(base,'-begin')
cfg=jsondecode(fileread(fullfile(base,'run.json')));
points=cfg.settings(1:390,:);
assert(isequal(size(points),[390 9]) && all(points(:,9)==0))
names={'seed','rate','nmse','utility','inv','overlap','power_error',...
       'modulus','box','w_residual','phase_residual','rotation_residual'};
pack.keys=names;
total=0; peak=zeros(1,11); cross=0; tangencies=0; best=0; worst=0;
for lo=first:8:stop-1
    hi=min(46,lo+8);
    label=sprintf('%02d-%02d.csv',lo,hi);
    loc=fullfile(folder,'checks');
    tbl=readtable(fullfile(loc,['pairs-' label]),'Delimiter',',','TextType','string');
    n=height(tbl);
    assert(isequal(tbl.pair,(lo*40:min(hi*40,1831)-1)'))
    z=readmatrix(fullfile(loc,['contacts-' label]),'NumHeaderLines',1,'Delimiter',',');
    if isempty(z),z=zeros(0,9);end
    refs=zeros(2*n,11);
    cosines=zeros(2*n,1);
    pack.jobs=cell(2*n,1);
    i=0;
    for g=lo:hi-1
        file=sprintf('group-%03d.json',g);
        initial=jsondecode(fileread(fullfile(folder,'starts',file)));
        final=jsondecode(fileread(fullfile(folder,'results',file)));
        assert(numel(initial)==numel(final))
        for j=1:numel(initial)
            i=i+1;
            a=one(initial,j); b=one(final,j);
            assert(a.id==b.id && a.id==tbl.id(i) && a.seed==b.seed && a.seed==tbl.seed(i))
            assert(a.source==b.source && a.source==tbl.source(i))
            assert(strcmp(a.why,b.why) && strcmp(b.why,tbl.why(i)) && strcmp(b.chosen,tbl.chosen(i)))
            c=points(a.id+1,:);m=prod(c(1:2));
            for h=1:2
                index=2*i+h-2;
                if h==1,branch='before_';state=a.state;else,branch='after_';state=b.state;end
                s.id=2*tbl.pair(i)+h;
                s.config=c;
                w=reshape(state.w(1,:)+1i*state.w(2,:),m+c(3),m).';
                s.w=reshape(w,1,m,m+c(3));
                s.phase=state.phase(1,:)+1i*state.phase(2,:);
                s.angle=state.angles(:)';
                for r=1:11,refs(index,r)=tbl.([branch names{r+1}])(i);end
                cosines(index)=tbl.([branch 'cosine'])(i);
                s.records=[a.seed refs(index,:)];
                pack.jobs{index}=s;
            end
        end
    end
    report=verify_states({pack},z);
    assert(i==n && report.count==2*n && report.checked==2*n)
    assert(isequal(report.ids,2*tbl.pair(1)+(1:2*n)))
    assert(max(abs([report.cases.margins]'-cosines))<1e-12)
    scores=vertcat(report.cases.means);
    assert(max(abs(scores-refs(:,1:3)),[],'all')<1e-7)
    delta=scores(2:2:end,:)-scores(1:2:end,:);
    contrast=[tbl.change_rate tbl.change_nmse tbl.change_utility];
    assert(max(abs(delta-contrast),[],'all')<1e-7 && min(delta(:,3))>-1e-8)
    peak=max(peak,report.peak);
    cross=max(cross,report.raw_max);
    total=total+n;
    tangencies=tangencies+report.contacts;
    best=max(best,max(delta(:,3)));
    worst=min(worst,min(delta(:,3)));
end
result=struct('pairs',total,'states',2*total,'maximum_error',peak,'contacts',tangencies,...
              'rotation_without_signs',cross,'max_gain',best,'min_gain',worst);
end

function y=one(x,i)
if iscell(x),y=x{i};else,y=x(i);end
end
