function out=check_extension(folder)
%CHECK_EXTENSION Rebuild every physical channel, objective and residual pair.
% Uses only public real channel draws, physical settings, and saved controls.
home=fileparts(mfilename('fullpath'));
if nargin==0,folder=home;end
base=fullfile(fileparts(fileparts(home)),'isac');
saved=path;
cleanup=onCleanup(@()path(saved)); %#ok<NASGU>
addpath(base,'-begin');
cfg=jsondecode(fileread(fullfile(base,'run.json')));
points=cfg.settings(1:390,:);
scope=jsondecode(fileread(fullfile(folder,'scope.json')));
before=blocks(folder,'before');
after=blocks(folder,'after');
t=readtable(fullfile(folder,'pairs.csv'),'Delimiter',',','TextType','string');
n=height(t);
assert(n==scope.eligible && n==numel(before) && n==numel(after));
assert(isequal(size(points),[390 9]) && all(points(:,9)==0));
assert(scope.threshold==1e-5 && scope.grazing==1e-7 && scope.floor==1e-14);
assert(all(diff(100*t.id+t.seed)>0) && all(t.seed>=1 & t.seed<=100));
keys={'seed','rate','nmse','utility','inv','overlap','power_error',...
      'modulus','box','w_residual','phase_residual','rotation_residual'};
pack.keys=keys;
pack.jobs=cell(2*n,1);
reference=zeros(2*n,11);
cosines=zeros(2*n,1);
draw=cell(8,6);
targets=zeros(2*n,2);
desired=zeros(2*n,2);
for i=1:n
    a=before{i}; b=after{i};
    assert(a.id==b.id && a.seed==b.seed && t.id(i)==a.id && t.seed(i)==a.seed);
    c=points(1+a.id,:);
    assert(isequal(c,a.config(:)')&&isequal(c,b.config(:)'));
    assert(t.group(i)==string(a.group) && t.group(i)==string(b.group));
    assert(t.chosen(i)==string(b.chosen) && t.previous_stop(i)==string(a.reason));
    m=prod(c(1:2));
    if isempty(draw{m,c(3)})
        pathdraw=fullfile(base,'draws',sprintf('m%dk%d.csv',m,c(3)));
        draw{m,c(3)}=readmatrix(pathdraw,'FileType','text','Delimiter',',');
    end
    bridge=draw{m,c(3)}(a.seed,end-11:end);
    for j=1:2
        index=2*(i-1)+j;
        if j==1
            branch='before_'; z=a.state;
        else
            branch='after_'; z=b.state;
        end
        s.id=index; s.config=c;
        w=reshape(z.w(1,:)+1i*z.w(2,:),m+c(3),m).';
        s.w=reshape(w,1,m,m+c(3));
        s.phase=z.phase(1,:)+1i*z.phase(2,:);
        s.angle=z.angles(:)';
        targets(index,:)=target_power(c,bridge,w,s.phase(:),s.angle);
        desired(index,:)=[t.([branch 'target_1'])(i), t.([branch 'target_2'])(i)];
        for h=1:11
            reference(index,h)=t.([branch keys{h+1}])(i);
        end
        s.records=[a.seed reference(index,:)];
        cosines(index)=t.([branch 'minimum_cosine'])(i);
        pack.jobs{index}=s;
    end
end
report=verify_states({pack});
assert(report.count==2*n && report.checked==2*n);
assert(isequal([report.cases.id],1:2*n));
angles=[report.cases.margins]';
assert(min(angles)>scope.grazing && max(abs(angles-cosines))<1e-12);
% Each verify_states job is a single state. Its relative differences give
% an independent enclosure of the native residual on either side of the
% tabulated value. Do not count an inconclusive comparison as a pass.
err=vertcat(report.cases.err).*max(1,abs(reference));
actual=vertcat(report.cases.means);
assert(max(abs(actual-reference(:,1:3)),[],'all')<1e-7);
gain=actual(2:2:end,3)-actual(1:2:end,3);
assert(min(gain)>-1e-8 && max(abs(gain-t.utility_change))<1e-8);
low=max(reference(:,9:11)-err(:,9:11),[],2);
high=max(reference(:,9:11)+err(:,9:11),[],2);
assert(all(low(1:2:end)>scope.threshold));
passed=high(2:2:end)<=scope.threshold;
failed=low(2:2:end)>scope.threshold;
assert(all(passed+failed==1) && isequal(passed,logical(t.passed)));
% Compare both illuminated samples, even if only one remains visible.
% Use their total as scale near a null in one of the two directions.
total=sum(targets,2);
targeterr=max(abs(targets-desired),[],2)./reference(:,5);
assert(max(targeterr)<2e-6 && max(abs(total-reference(:,5))./reference(:,5))<2e-6);
clearance=reference(:,5)-err(:,5)-scope.floor;
native=total-scope.floor;
out=struct('states',2*n,'pairs',n,'passed',sum(passed),'remaining',sum(failed),...
    'minimum_cosine',min(angles),'minimum_native_gain',min(gain),...
    'min_enclosed_clearance',min(clearance),'ambiguous_overlap',sum(clearance<=0),...
    'max_target_error',max(targeterr),'min_target_clearance',min(native),...
    'before_not_above',sum(native(1:2:end)<=0),'after_not_above',sum(native(2:2:end)<=0),...
    'before_one_dark',sum(min(targets(1:2:end,:),[],2)==0),...
    'after_one_dark',sum(min(targets(2:2:end,:),[],2)==0),...
    'keys',{keys(2:end)},'max_errors',report.peak,'release',report.release);
if isfile(fullfile(folder,'challenge.json'))
    out.alternatives=check_receivers(folder,after,points,draw,keys,scope);
end
end


function power=target_power(c,v,w,t,r)
% Separately recover the two target powers with ideal phase and power.
% Only the two BS to RIS taps and the two desired bearings are needed.
az=pi/180*[36,144]; el=pi/180*[27,9];
targets=unit(az,el);
departure=unit((v([1 5])-.5)*2*pi,(v([2 6])-.5)*(2*pi/3));
B=response(c(1),c(2),[targets,departure],r(1:3),0,c(4));
F=B(:,1:2);
if c(8)>=0
    arrival=unit((v([3 7])-.5)*2*pi,(v([4 8])-.5)*(2*pi/3));
    R=response(6,6,[targets,arrival],r(4:6),10,c(4));
    taps=.05*(v(9:10)+1i*v(11:12));
    projection=R(:,3:4)'*((t./abs(t)).*R(:,1:2));
    F=F+(B(:,3:4).*taps)*projection;
end
w=w*(sqrt(10^((c(5)-30)/10))/norm(w,'fro'));
power=sum(abs(w'*F).^2,1);
end


function d=unit(az,el)
d=[cos(el).*cos(az);cos(el).*sin(az);sin(el)];
end


function f=response(m,n,d,r,offset,b)
% Rotate each incoming direction into its local frame.
x=d(1,:);
y=d(2,:)*cos(r(1))+d(3,:)*sin(r(1));
z=d(3,:)*cos(r(1))-d(2,:)*sin(r(1));
u=x*cos(r(2))-z*sin(r(2));
normal=x*sin(r(2))+z*cos(r(2));
first=u*cos(r(3))+y*sin(r(3));
second=y*cos(r(3))-u*sin(r(3));
if b==0
    gain=sqrt(2)*(normal>0);
else
    assert(b==2);
    gain=sqrt(6)*max(0,normal);
end
[a,h]=ndgrid((0:m-1)-(m-1)/2,(0:n-1)-(n-1)/2);
f=exp(1i*pi*(a(:)*first+h(:)*second+20*offset*x)).*gain;
end


function items=blocks(folder,kind)
files=dir(fullfile(folder,'states',[kind '-*.json']));
items={};
for i=1:numel(files)
    assert(strcmp(files(i).name,sprintf('%s-%02d.json',kind,i-1)));
    q=jsondecode(fileread(fullfile(files(i).folder,files(i).name)));
    for j=1:numel(q)
        if iscell(q),z=q{j};else,z=q(j);end
        items{end+1}=z; %#ok<AGROW>
    end
end
end
function out=check_receivers(folder,after,points,draw,keys,scope)
% Evaluate every alternative in its *destination* domain. A pass at the
% original weight or power does not imply a pass here.
meta=jsondecode(fileread(fullfile(folder,'challenge.json')));
n=meta.picked;
if n==0
    out=struct('states',0,'passed',0);
    return
end
changes=readtable(fullfile(folder,'exchanges.csv'),'Delimiter',',','TextType','string');
assert(height(changes)==n && all(diff(changes.id*100+changes.seed)>0));
lookup=zeros(390,100);
for j=1:numel(after)
    z=after{j};
    lookup(1+z.id,z.seed)=j;
end
pack.keys=keys;
pack.jobs=cell(n,1);
scores=zeros(n,11);
powers=zeros(n,2);
for j=1:n
    id=changes.id(j);
    extra=changes.extra_id(j);
    k=changes.seed(j);
    z=after{lookup(1+extra,k)};
    c=points(id+1,:);
    a=points(extra+1,:);
    assert(isequal(c([1:4 9]),a([1:4 9])) && (c(8)<0)==(a(8)<0));
    assert(all(c(7:8)>=a(7:8)) && c(6)==changes.rho(j) && c(4)==changes.exponent(j));
    assert(z.id==extra && k==z.seed && ~strcmp(z.chosen,'original'));
    scale=10^((c(5)-a(5))/10);
    assert(abs(changes.scale(j)-scale)<1e-12);
    v=z.state;
    m=c(1)*c(2);
    W=sqrt(scale)*reshape(v.w(1,:)+1i*v.w(2,:),m+c(3),m).';
    g.config=c;
    g.id=j;
    g.w=reshape(W,1,m,m+c(3));
    g.phase=v.phase(1,:)+1i*v.phase(2,:);
    g.angle=v.angles(:)';
    for h=1:11
        scores(j,h)=changes.(keys{h+1})(j);
    end
    g.records=[k scores(j,:)];
    pack.jobs{j}=g;
    bridge=draw{m,c(3)}(k,end-11:end);
    powers(j,:)=target_power(c,bridge,W,g.phase(:),g.angle);
end
v=verify_states({pack});
assert(v.count==n && v.checked==n && isequal([v.cases.id],1:n));
actual=vertcat(v.cases.means);
gain=actual(:,3)-changes.old_utility;
assert(min(gain)>meta.threshold && max(abs(gain-changes.gain))<1e-8);
margins=[v.cases.margins]';
assert(min(margins)>scope.grazing && max(abs(changes.minimum_cosine-margins))<1e-12);
err=vertcat(v.cases.err).*max(1,abs(scores));
low=max(scores(:,9:11)-err(:,9:11),[],2);
high=max(scores(:,9:11)+err(:,9:11),[],2);
passed=high<=scope.threshold;
assert(all(passed | low>scope.threshold) && isequal(passed,logical(changes.passed)));
assert(sum(passed)==meta.new_passed);
targeterr=max(abs(powers-[changes.target_1 changes.target_2]),[],2)./scores(:,5);
assert(max(targeterr)<2e-6);
out=struct('states',n,'passed',sum(passed),'minimum_cosine',min(margins),...
    'minimum_gain',min(gain),'ambiguous_overlap',sum(scores(:,5)-err(:,5)<=scope.floor),...
    'target_not_above',sum(sum(powers,2)<=scope.floor),'max_target_error',max(targeterr),...
    'max_errors',v.peak);
end
