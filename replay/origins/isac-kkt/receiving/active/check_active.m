function out=check_active(first,stop,folder,paired)
%CHECK_ACTIVE Independent direct-channel check, setting IDs [first,stop).
%   check_active() reads all accepted no-RIS controls and the public draws.
%   check_active(0,3) covers setting 2. Angles are in radians in the CSVs.
if nargin < 1 || isempty(first), first=0; end
if nargin < 2 || isempty(stop), stop=390; end
here=fileparts(mfilename('fullpath'));
if nargin < 3 || isempty(folder), folder=here; end
assert(first==fix(first) && stop==fix(stop) && 0<=first && first<stop && stop<=390)
primary=fullfile(fileparts(fileparts(fileparts(here))),'isac');
protocol=jsondecode(fileread(fullfile(primary,'run.json')));
settings=protocol.settings(1:390,:);
ids=find(settings(:,7)>0 & settings(:,8)<0)-1;
assert(numel(ids)==65)
ids=ids(ids>=first & ids<stop);
assert(~isempty(ids))
if nargin>=4 && paired
    ids=ids(settings(ids+1,4)==0);
    assert(~isempty(ids))
    out=check_followups(first,stop,folder,primary,ids,settings);
    return
end
boundaries=readmatrix(fullfile(folder,'contacts.csv'),'NumHeaderLines',1);
if isempty(boundaries),boundaries=zeros(0,8);end
lens=struct('rate',0,'nmse',0,'utility',0,'relativeA',0,'relativeB',0,...
            'relativeTargets',0,'minimum_cosine',0,'bridge_cosine',0,...
            'power',0,'angle',0,'digital',0,'gradient',0,'ordinary',0,...
            'conic',0,'charge',0,'side',0,'polar',0,'finite',0,'contact',0);
high=fieldnames(lens);
count=zeros(1,14);
low=inf(1,5);
for i=ids'
    cfg=settings(i+1,:);
    m=cfg(1)*cfg(2); k=cfg(3);
    assert(cfg(9)==0 && cfg(8)<0 && ismember(cfg(4),[0 2]))
    file=sprintf('bs-%03d.csv',i);
    C=readmatrix(fullfile(folder,'controls',file),'NumHeaderLines',1);
    [T,index]=diagnostic(fullfile(folder,'tests',file));
    input=readmatrix(fullfile(primary,'draws',sprintf('m%dk%d.csv',m,k)));
    assert(isequal(size(C),[100,7+2*m*(m+k)]) && all(isfinite(C(:))))
    assert(isequal(C(:,1),(1:100)') && all(T(:,index.id)==i) && ...
        isequal(T(:,index.seed),C(:,1)) && isequal(input(:,1),C(:,1)))
    for j=1:100
        g=geometry(cfg,input(j,:));
        signs=boundaries(boundaries(:,1)==i & boundaries(:,2)==j,:);
        z=reshape(C(j,8:end),[],2);
        W=reshape(complex(z(:,1),z(:,2)),m+k,m).';
        r=C(j,5:7)';
        [e,n,h]=inspect(g,W,r,T(j,:),index,signs);
        for u=1:numel(high)
            name=high{u};
            lens.(name)=max(lens.(name),e.(name));
        end
        count=count+n;
        low=min(low,h);
    end
end
assert(count(1)==numel(ids)*100)
assert(count(6)==sum(boundaries(:,1)>=first & boundaries(:,1)<stop))
assert(max([lens.rate,lens.nmse,lens.utility,lens.power,lens.angle])<1e-8)
assert(max([lens.relativeA,lens.relativeB,lens.relativeTargets])<2e-5)
assert(max([lens.minimum_cosine,lens.bridge_cosine,lens.contact])<1e-13)
assert(max([lens.gradient,lens.ordinary,lens.digital,lens.conic])<2e-6)
assert(lens.finite<1e-8 && lens.polar<1e-7)
assert(low(1)>1e-14 && low(2)>1e-20)
out=struct('first',first,'stop',stop,'settings',numel(ids),'states',count(1),...
    'ordinary',count(2),'clear',count(3),'ordinary_disputes',count(4),...
    'clear_disputes',count(5),'contacts',count(6),'native_side_disputes',count(7),...
    'moved',count(8),'valid',count(9),'released',count(10),'never_moved',count(11),...
    'physical_switch_disputes',count(12),'old_switch_disputes',count(13),...
    'guard_disputes',count(14),'maximum',lens,'min_A',low(1),'min_B',low(2),...
    'min_guard_clearance',low(3),'min_bridge',low(4),'min_C',low(5),...
    'matlab',version('-release'));
end


function [T,ix]=diagnostic(file)
fid=fopen(file,'rt');
assert(fid~=-1)
line=fgetl(fid);
fclose(fid);
labels=strsplit(line,',');
labels(strcmp(labels,'switch'))={'flipped'};
ix=cell2struct(num2cell(1:numel(labels)),labels,2);
T=readmatrix(file,'NumHeaderLines',1);
assert(size(T,2)==numel(labels) && all(isfinite(T(:))))
end


function g=geometry(c,data)
% No surface path enters the steering matrix. The last two BS directions
% are reconstructed separately only to test the retired eligibility filter.
g.k=c(3); g.b=c(4); g.P=10^((c(5)-30)/10); g.rho=c(6);
g.limit=(pi/180)*c(7);
m=prod(c(1:2)); k=g.k;
block=reshape(data(2+2*m*k:end-12),8,[]);
user=reshape(block(1:4,1:k),2,[]);
g.tap=.05*complex(block(5:6,1:k),block(7:8,1:k));
[az,el]=meshgrid(-180:36:180,-45:18:45);
g.desired=double((az(:)==36 & el(:)==27) | (az(:)==144 & el(:)==9));
assert(nnz(g.desired)==2)
grid=[cosd(az(:)).*cosd(el(:)), sind(az(:)).*cosd(el(:)), sind(el(:))]';
g.U=[ray(user),grid];
t=data(end-11:end);
g.unused=ray(reshape(t([1 2 5 6]),2,[]));
[i,j]=ndgrid((1:c(1))-(c(1)+1)/2,(1:c(2))-(c(2)+1)/2);
g.pos=[i(:) j(:) zeros(m,1)]; % half-wavelength units
end


function u=ray(h)
az=2*pi*(h(1,:)-.5);
el=(2*pi/3)*(h(2,:)-.5);
u=[cos(az).*cos(el);sin(az).*cos(el);sin(el)];
end


function [o,R,dR]=pose(r)
% Intrinsic convention equivalent to Rx*Ry*Rz.
c=cos(r);s=sin(r);
X=[1 0 0;0 c(1) -s(1);0 s(1) c(1)];
Y=[c(2) 0 s(2);0 1 0;-s(2) 0 c(2)];
Z=[c(3) -s(3) 0;s(3) c(3) 0;0 0 1];
R=X*Y*Z;
o=R(:,3);
if nargout>=3
    dX=[0 0 0;0 -s(1) -c(1);0 c(1) -s(1)];
    dY=[-s(2) 0 c(2);0 0 0;-c(2) 0 -s(2)];
    dZ=[-s(3) -c(3) 0;c(3) -s(3) 0;0 0 0];
    dR=cat(3,dX*Y*Z,X*dY*Z,X*Y*dZ);
end
end


function F=surface_free(V,g)
t=2*g.k;
weighted=V(:,1:t).*g.tap(:).';
F=[weighted(:,1:2:end)+weighted(:,2:2:end),V(:,t+1:end)];
end


function [v,d]=shot(g,W,r,signs)
if nargout>=2,[n,R,dR]=pose(r);else,[n,R]=pose(r);end
u=g.U;
c=u'*n; unused=g.unused'*n;
factor=sqrt(2*(g.b+1));
if g.b==2
    amplitude=factor*max(c,0);
else
    amplitude=factor*double(c>0);
end
carrier=exp(1i*pi*(g.pos*(R'*u)));
V=carrier.*amplitude.';
F=surface_free(V,g);
Y=F'*W;
p=abs(Y).^2;
k=g.k;
diagID=sub2ind(size(p),(1:k)',(1:k)');
signal=p(diagID);
p(diagID)=0;
inter=.001+sum(p(1:k,:),2);
rate=sum(log1p(signal./inter))/log(2);
beam=sum(p(k+1:end,:),2);
A=g.desired'*beam;
B=beam'*beam;
beta=A/max(realmin,B);
if B<=1e-20,beta=0;end
err=g.desired-beta*beam;
nmse=(err'*err)/2;
v=struct('rate',rate,'nmse',nmse,'utility',rate-g.rho*nmse,'A',A,'B',B,...
         'T',beam(g.desired>0),'c',c,'unused',unused);
if nargout<2,return,end
% Do not alter the physical evaluation. Near zero independently log which
% one-sided slope MATLAB would take, then compare against the decimal side.
active=(c>0);
err_c=0; mismatched=0;
for j=1:size(signs,1)
    col=signs(j,3);
    high=signs(j,6);
    assert(signs(j,4)==g.b)
    err_c=max(err_c,abs(c(col)-high));
    mismatched=mismatched+(active(col)~=(high>0));
    active(col)=(high>0);
end
total=inter+signal;
scale=1./(log(2)*total);
q=[-(signal./inter).*scale;g.rho*beta*err]*ones(1,size(W,2));
q(diagID)=scale;
gw=F*(2*q.*Y);
lambda=max(0,real(W(:)'*gw(:))/sum(abs(W(:)).^2));
wdiff=sqrt(g.P)*norm(gw-lambda*W,'fro');
angle=zeros(3,1);
slope=zeros(numel(c),3);
for j=1:3
    H=dR(:,:,j);
    slope(:,j)=u'*H(:,3);
    dV=(1i*pi*V).*(g.pos*(H'*u));
    if g.b==2
        dV=dV+carrier.*(factor*active.*slope(:,j)).';
    end
    dF=surface_free(dV,g);
    dp=2*real(conj(Y).*(dF'*W));
    dt=sum(dp(1:k,:),2);
    ds=dp(diagID);
    dr=sum(dt./total-(dt-ds)./inter)/log(2);
    angle(j)=dr+g.rho*beta*(err'*sum(dp(k+1:end,:),2));
end
box=angle;
box((r>=g.limit & angle>0) | (r<=-g.limit & angle<0))=0;
[conic,charge,polar]=cone(r,g.limit,c,active,slope,angle,box(3));
d=struct('w',wdiff,'g',angle,'ordinary',max(wdiff,norm(box)),...
    'conic',conic,'charge',charge,'side',max([conic,charge,wdiff]),...
    'polar',polar,'contact',err_c,'mismatched',mismatched);
end


function [residual,bill,polar]=cone(r,L,c,active,slope,g,roll)
% In the first two coordinates an outside point projects to zero or a ray.
% If a feasible pair of generators spans the gradient, its residual is zero.
idx=abs(c)<=2e-6;
N=(1-2*double(active(idx))).*slope(idx,1:2);
gap=abs(c(idx));
for j=1:2
    if abs(r(j))>=L
        row=zeros(1,2);row(j)=sign(r(j));
        N(end+1,:)=row;gap(end+1,1)=0; %#ok<AGROW>
    end
end
len=hypot(N(:,1),N(:,2));
keep=len>0;
Q=N(keep,:)./len(keep);
cost=gap(keep)./len(keep);
v=g(1:2);
z=v;best=norm(z);bill=0;
for i=1:size(Q,1)
    a=Q(i,:)';
    price=max(0,a'*v);
    difference=v-price*a;
    if norm(difference)<best
        z=difference;best=norm(z);bill=price*cost(i);
    end
    for j=1:i-1
        pair=[a Q(j,:)'];
        delta=pair(1,1)*pair(2,2)-pair(1,2)*pair(2,1);
        if abs(delta)<1e-14, continue, end
        coeff=pair\v;
        if all(coeff>=0)
            difference=v-pair*coeff;
            paid=cost([i,j])'*coeff;
            if norm(difference)<best || (norm(difference)==best && paid<bill)
                z=difference;best=norm(z);bill=paid;
            end
        end
    end
end
polar=max([0;Q*z])/max(1,norm(g));
residual=hypot(best,roll);
end


function [errors,counts,minimum,events]=inspect(g,W,r,row,I,signs)
events=zeros(0,10);
[v,d]=shot(g,W,r,signs);
power=abs(sum(abs(W(:)).^2)-g.P);
pose_error=max([0;abs(r)-g.limit]);
c=min(abs(v.c));unused=min(abs(v.unused));
assert(v.A>1e-14 && v.B>1e-20 && power<1e-9 && pose_error<1e-12)
guard_gap=1;
if ~g.b
    guard_gap=c-1e-9;
    assert(guard_gap>-3e-15)
    if ~isfield(g,'followup'), assert(unused>1e-9-3e-15), end
    if guard_gap<=0
        events(end+1,:)=[0 c unused v.A v.B 0 0 0 1 double(row(I.bridge)>1e-9)];
    end
end
g0=row([I.gx,I.gy,I.gz])';
p0=row([I.T1,I.T2])';
errors=struct('rate',abs(v.rate-row(I.rate)), 'nmse',abs(v.nmse-row(I.nmse)),...
    'utility',abs(v.utility-row(I.utility)),'relativeA',abs(v.A/row(I.A)-1),...
    'relativeB',abs(v.B/row(I.B)-1),...
    'relativeTargets',max(abs(v.T-p0))/v.A,...
    'minimum_cosine',abs(c-row(I.c)),'bridge_cosine',abs(unused-row(I.bridge)),...
    'power',power,'angle',pose_error,'digital',abs(d.w-row(I.w)),...
    'gradient',max(abs(d.g-g0))./max(1,max(abs(g0))),...
    'ordinary',abs(d.ordinary-row(I.ordinary))/max(1,d.ordinary),...
    'conic',abs(d.conic-row(I.branch)),'charge',abs(d.charge-row(I.slack)),...
    'side',abs(d.side-row(I.side)),'polar',d.polar,'contact',d.contact);
peak=zeros(2,1);old_peak=zeros(2,1);
moved=0; valid=0; old=0; changed=0; old_changed=0; unresolved=0;
for j=0:11
    scales=[2e-7 pi/18000];
    k=floor(j/6)+1;
    axis=floor(mod(j,6)/2)+1;
    point=r;
    point(axis)=min(g.limit,max(-g.limit,r(axis)+(-1)^j*scales(k)));
    is_move=point(axis)~=r(axis);
    moved=moved+is_move;
    assert(is_move==logical(bitget(uint16(row(I.moved)),j+1)))
    if ~is_move, continue, end
    trial=shot(g,W,point,[]);
    live=min(abs(trial.c));
    allowed=(trial.A>1e-14 && trial.B>1e-20 && (g.b~=0 || live>1e-9));
    was_allowed=allowed && (g.b~=0 || min(abs(trial.unused))>1e-9);
    % A failed agreement is explicitly reported. No altered labels are
    % substituted when computing the two maximum admissible gains.
    mismatch=(allowed~=logical(bitget(uint16(row(I.valid)),j+1))) || ...
             (was_allowed~=logical(bitget(uint16(row(I.old_valid)),j+1)));
    unresolved=unresolved+mismatch;
    if mismatch
        events(end+1,:)=[j+1 live min(abs(trial.unused)) trial.A trial.B ...
            trial.utility-v.utility allowed was_allowed ...
            double(bitget(uint16(row(I.valid)),j+1)) double(bitget(uint16(row(I.old_valid)),j+1))]; %#ok<AGROW>
    end
    valid=valid+allowed; old=old+was_allowed;
    if allowed,peak(k)=max(peak(k),trial.utility-v.utility);end
    if was_allowed,old_peak(k)=max(old_peak(k),trial.utility-v.utility);end
    other=any((v.c>0)~=(trial.c>0));
    old_other=other||any((v.unused>0)~=(trial.unused>0));
    changed=changed+((allowed&&other)~=logical(bitget(uint16(row(I.flipped)),j+1)));
    old_changed=old_changed+((was_allowed&&old_other)~=logical(bitget(uint16(row(I.old_switch)),j+1)));
end
errors.finite=max(abs([peak;old_peak]-row([I.micro,I.tick,I.old_micro,I.old_tick])'));
ordinary=(d.ordinary<=1e-5);
clear=(d.side<=1e-5 && max(peak)<=1e-6);
counts=[1,ordinary,clear,ordinary~=(row(I.ordinary)<=1e-5),...
        clear~=row(I.clear),size(signs,1),d.mismatched,moved,valid,valid-old,...
        12-moved,changed,old_changed,unresolved];
minimum=[v.A,v.B,guard_gap,unused,c];
end


function W=beam(values,m,k)
z=reshape(values,[],2);
assert(size(z,1)==m*(m+k))
W=reshape(complex(z(:,1),z(:,2)),m+k,m).';
end


function [count,notes]=root_checks(folder,i,cfg,C,draws)
% Each listed center is on an unused-ray zero. This classification is a
% diagnostic. Those directions are never added to the direct response.
filename=fullfile(folder,'tests',sprintf('walls-%03d.csv',i));
fid=fopen(filename,'rt');
labels=strsplit(fgetl(fid),',');
fclose(fid);
ix=cell2struct(num2cell(1:numel(labels)),labels,2);
T=readmatrix(filename,'NumHeaderLines',1);
assert(all(T(:,ix.id)==i))
count=zeros(1,6);
notes=zeros(1,3);
for j=1:size(T,1)
    row=T(j,:);
    seed=row(ix.seed);
    g=geometry(cfg,draws(seed,:));
    W=beam(C(seed,8:end),prod(cfg(1:2)),g.k);
    r=C(seed,5:7)';
    a=row(ix.axis);
    original=shot(g,W,r,[]);
    r(a)=row(ix.center);
    center=shot(g,W,r,[]);
    center_error=abs(center.unused(row(ix.unused_path)));
    assert(center_error<=1e-9 && abs(r(a))<=g.limit+1e-14)
    legal=all(abs(center.c)>1e-9) && center.A>1e-14 && center.B>1e-20;
    assert(legal==logical(row(ix.admissible)))
    assert(row(ix.paired)==row(ix.admissible))
    gain=0;alt=0;
    if legal
        r(a)=row(ix.neighbor);
        neighbor=shot(g,W,r,[]);
        assert(all(abs(neighbor.unused)>1e-9) && abs(r(a))<=g.limit+1e-14)
        assert(all(abs(neighbor.c)>1e-9) && neighbor.A>1e-14 && neighbor.B>1e-20)
        assert(isequal(center.c>0,neighbor.c>0))
        gain=center.utility-original.utility;
        alt=neighbor.utility-original.utility;
        notes(2)=max(notes(2),abs(gain-row(ix.gain)));
        notes(3)=max(notes(3),abs(alt-row(ix.neighbor_gain)));
    end
    count=count+[1 legal row(ix.selected) gain>1e-7 alt>1e-7 (gain>1e-7 && alt<=1e-7)];
    notes(1)=max(notes(1),center_error);
end
end


function out=check_followups(first,stop,folder,primary,ids,settings)
% Repeat all four rows of the comparison with direct directions only.
roles={'band','neighbor','legacy','physical'};
summary=zeros(4,8);
count=zeros(1,14);lo=inf(1,5);
maxima=struct;
root_stats=zeros(1,6);root_error=zeros(1,3);conflicts=zeros(0,14);
before=0; starts=0; improvements=0;
for i=ids'
    cfg=settings(i+1,:);
    m=prod(cfg(1:2));k=cfg(3);
    C=readmatrix(fullfile(folder,'controls',sprintf('bs-%03d.csv',i)),'NumHeaderLines',1);
    draws=readmatrix(fullfile(primary,'draws',sprintf('m%dk%d.csv',m,k)));
    [u,v]=root_checks(folder,i,cfg,C,draws);
    root_stats=root_stats+u;
    root_error=max(root_error,v);
    for role=1:4
        f=fullfile(folder,'results',sprintf('%s-%03d.csv',roles{role},i));
        [T,I]=diagnostic(f);
        assert(numel(unique(T(:,I.seed)))==size(T,1) && all(T(:,I.id)==i))
        if role==1
            common=T(:,I.seed);
            assert(numel(common)==u(3))
        elseif role<4
            assert(isequal(T(:,I.seed),common))
        end
        if role==2
            neighbor=T(:,[I.start_axis I.start_angle]);
        elseif role==3
            assert(isequal(T(:,[I.start_axis I.start_angle]),neighbor))
        end
        for j=1:size(T,1)
            row=T(j,:);
            seed=row(I.seed);
            g=geometry(cfg,draws(seed,:));
            g.followup=true;
            W=beam(C(seed,8:end),m,k);
            r=C(seed,5:7)';
            initial=shot(g,W,r,[]);
            before=max(before,abs(initial.utility-row(I.before)));
            r(row(I.start_axis))=row(I.start_angle);
            trial=shot(g,W,r,[]);
            assert(max(abs(r))<=g.limit+1e-14 && trial.A>1e-14 && trial.B>1e-20)
            assert(min(abs(trial.c))>1e-9)
            if role==1
                assert(min(abs(trial.unused))<=1e-9)
            elseif role<=3
                assert(min(abs(trial.unused))>1e-9)
            else
                assert(any((trial.c>0)~=(initial.c>0)))
            end
            starts=max(starts,abs(trial.utility-row(I.initial)));
            control=beam(row(I.real0:end),m,k);
            angle=row([I.x I.y I.z])';
            [e,n,h,details]=inspect(g,control,angle,row,I,zeros(0,8));
            if ~isempty(details)
                origin=repmat([i seed role row(I.promote)],size(details,1),1);
                conflicts=[conflicts;origin details]; %#ok<AGROW>
            end
            names=fieldnames(e);
            if isempty(fieldnames(maxima)), maxima=e; end
            for z=1:numel(names)
                name=names{z}; maxima.(name)=max(maxima.(name),e.(name));
            end
            count=count+n;lo=min(lo,h);
            terminal=shot(g,control,angle,[]);
            gain=terminal.utility-initial.utility;
            improvements=max(improvements,abs(gain-row(I.gain)));
            assert(terminal.utility>=trial.utility-1e-8)
            selected=gain>1e-7 && n(3)==1 && row(I.safe)==1 && row(I.independent)==1;
            summary(role,:)=summary(role,:)+[1 n(3) (gain>1e-7) selected ...
                (selected~=row(I.promote)) (h(3)<=0) (selected && h(3)<=0) n(5)];
        end
    end
end
assert(max([before,starts,improvements,root_error])<1e-8)
assert(max([maxima.rate,maxima.nmse,maxima.utility,maxima.finite,maxima.power,maxima.angle])<1e-8)
assert(max([maxima.gradient,maxima.digital,maxima.ordinary,maxima.conic])<2e-6)
assert(lo(1)>1e-14 && lo(2)>1e-20)
out=struct('first',first,'stop',stop,'settings',numel(ids),'states',count(1),...
    'root_tests',root_stats,'root_error',root_error,'baseline_error',before,...
    'conflicts',conflicts,...
    'initial_error',starts,'gain_error',improvements,'per_arm',summary,...
    'ordinary_disputes',count(4),'clear_disputes',count(5),'moved',count(8),...
    'valid',count(9),'guard_disputes',count(14),'maximum',maxima,...
    'min_A',lo(1),'min_B',lo(2),'min_guard_clearance',lo(3),...
    'min_bridge',lo(4),'matlab',version('-release'));
end
