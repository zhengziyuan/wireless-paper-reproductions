function status=echo_replay(folder,root)
%ECHO_REPLAY Verify stored native states against independent array sums.
%   status=echo_replay reads all published native cases and the two
%   geometry catalogues. No optimization or external toolbox is needed.
if nargin<1 || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2 || isempty(root)
    repo=fileparts(fileparts(fileparts(folder)));
    root=fullfile(repo,'strict','validation','mis-sensing-closed-20261229');
end
base=jsondecode(fileread(fullfile(root,'settings.json')));
extra=jsondecode(fileread(fullfile(root,'preprint','additional.json')));
names=dir(fullfile(folder,'cases-*.json'));
seen=false(150,1);
res=zeros(1,8);
count=0;pass=0;sel=0;fail=0;starts=0;directions=0;
match=0;match_win=0;improvement=0;recovered=0;extended=0;
counter=zeros(0,6);
eligible=0;matches_failed=0;residuals=zeros(1,2);misses=zeros(0,4);
for fi=1:numel(names)
    rows=jsondecode(fileread(fullfile(folder,names(fi).name)));
    for j=1:numel(rows)
        p=rowof(rows,j);
        assert(~seen(p.index+1))
        seen(p.index+1)=true;
        if p.index<92,s=base.points(p.index+1);
        else,s=extra(p.index-91);end
        for key={'Kphi','Ktheta','ms1','ms2','power_dbm'}
            assert(isequal(p.scene.(key{1}),s.(key{1})))
        end
        assert(p.n_starts==6000)
        [A,D,ang]=aperture(s);
        assert(max(abs(p.directions-ang),[],'all')<1e-11)
        k=size(A,1);
        S=size(D,2);
        M=size(A,2);
        N=size(D,1);
        cursor=p.cursor(:);
        skip=k*S;
        stride=skip+M+N;
        assert(isequal(cursor,[241219071;skip;advance(skip+1);advance(stride);advance(p.n_starts*stride)]))
        names0={'single_PRI','archive'};
        ratios=10^((s.power_dbm-30)/10)*[10^(-7.388),4.096e-6];
        for q=1:2
            b=p.designs.(names0{q});
            eta=ratios(q);
            assert(abs(b.level-eta)<=1e-12*eta && b.count==p.n_starts)
            [errors,miss,win,revisit]=inspect(b,A,D,ang,s,eta,ratios(3-q),p.max_steps);
            assert(all(isfinite(errors)) && max(errors)<1e-7)
            res=max(res,errors);
            count=count+1;
            starts=starts+p.n_starts;
            directions=directions+k;
            pass=pass+double(b.certificate.passed);
            fail=fail+miss;
            extended=extended+~isempty(b.refinement);
            residuals=max(residuals,[b.certificate.gradient,b.certificate.slack]);
            if ~b.certificate.passed
                misses(end+1,:)=[p.index,q,b.certificate.gradient,b.certificate.slack];
            end
            sel=sel+numel(b.trials);
            match=match+numel(b.warmups);
            eligible=eligible+~isempty(b.warmups);
            if ~isempty(b.warmups)
                counter(end+1,:)=[p.index q replace_starts(b)];
            end
            for h=1:numel(b.warmups)
                w=rowof(b.warmups,h);
                matches_failed=matches_failed+~w.passed;
            end
            match_win=match_win+double(win>1e-7);
            improvement=max(improvement,win);
            recovered=recovered+revisit;
        end
    end
end
assert(all(seen) && count==300 && starts==1800000)
status=struct('states',count,'directions',directions,'starts',starts,'phase_solves',sel,...
    'selected_pass',pass,'refinements',extended,'trial_misses',fail,'fixed_warmups',match,...
    'improved',match_win,'max_gain_db',improvement,'collision_escapes',recovered,...
    'max_errors',res,'max_selected_residuals',residuals,'misses',misses,...
    'matched_states',eligible,'warmup_misses',matches_failed,...
    'matched_budget',compare_budget(counter));
end


function a=rowof(X,j)
if iscell(X),a=X{j};else,a=X(j);end
end


function [A,D,ang]=aperture(s)
m=s.ms1(1);n=s.ms2(1);
p=m-n+1;
az=(0:s.Kphi-1)*90/max(1,s.Kphi-1);
if isscalar(az),az=45;end
pol=30+(0:s.Ktheta-1)*40/max(1,s.Ktheta-1);
if isscalar(pol),pol=50;end
[Azi,Theta]=meshgrid(az,pol);
a=reshape(Azi.',[],1)*pi/180;
t=reshape(Theta.',[],1)*pi/180;
ang=[cos(a).*sin(t),sin(a).*sin(t)];
K=numel(a);
A=zeros(K,m*m);
for i=1:K
    z=exp(2i*pi*(ang(i,:).'*(0:m-1))/3);
    A(i,:)=kron(z(1,:),z(2,:));
end
D=zeros(n*n,p*p);
for u=1:p*p
    r=floor((u-1)/p);c=mod(u-1,p);
    for h=1:n
        D((h-1)*n+(1:n),u)=m*(h-1+r)+c+(1:n);
    end
end
end


function result=advance(steps)
% Jump to a single Park-Miller output. The split multiplication avoids
% floating-point multiplication of two whole 31-bit integers.
a=16807;result=241219071;
while steps>0
    if mod(steps,2),result=product(result,a);end
    steps=floor(steps/2);
    a=product(a,a);
end
end


function z=product(x,y)
p=2147483647;
z=mod(x*mod(y,32768)+mod(x*floor(y/32768),p)*32768,p);
end

function [errors,missed,gain,escape]=inspect(b,A,D,ang,s,eta,other,cap)
k=size(A,1);M=size(A,2);
N=size(D,1);S=size(D,2);
z=b.solution;
p=b.phi*[1;1i];t=b.theta*[1;1i];
unit=max(abs(abs([p;t])-1));
assert(unit<1e-12)
[W,F,E,I,y]=direct(A,D,p,t,eta);
idx=z.schedule(:)+1;
assert(all(idx>=1 & idx<=S & mod(idx,1)==0))
where=(1:k).'+k*(idx-1);
hit=y(where);
target_err=norm(hit-z.per_target(:),inf);
decision_err=max(abs(hit-max(y,[],2)));
assert(abs(z.worst-min(hit))<1e-8)
assert(z.offset_count==numel(unique(idx)))
q=idx-1;g=s.ms1(1)-s.ms2(1);
assert(isequal(z.offset,[floor(q/(g+1)),mod(q,g+1)]))
assert(abs(z.upper_db+10*log10(ceil(k/S)-1+1/(eta*M^4)))<1e-8)
assert(z.worst<=z.upper_db+1e-8)
power_err=max(abs(10*log10(E(where))-z.snr(:)));
inter_err=max(abs(log1p(I(where))-log1p(z.interference(:))));
assert(max(abs(E(where)-z.echo(:))./(1+z.echo(:)))<1e-9)
cross=min(10*log10(E(where)./(eta/other+I(where))));
assert(abs(cross-b.other)<1e-7)
J=zeros(k,M+N);
for i=1:k
    u=idx(i);
    w=conj(F(:,u)).*A.*W(:,u).';
    grad=4*eta*(abs(F(:,u)).^2).*real(1i*w);
    allrows=(1:k)~=i;
    d=grad(i,:)/E(i,u)-sum(grad(allrows,:),1)/(1+I(i,u));
    J(i,:)=[d d(D(:,u))];
end
c=b.certificate;
a=c.multipliers(:);
assert(min(a)>-1e-12 && abs(sum(a)-1)<1e-10)
gradient=norm(a.'*J);
slack=sum(a.*(hit-min(hit)))*log(10)/10;
assert(isequal(c.schedule(:),idx-1))
assert(abs(c.last-min(hit)*log(10)/10)<1e-7)
assert(c.passed==(c.gradient<=1e-5 && c.slack<=1e-6))
if c.passed,assert(gradient<1.0001e-5 && slack<1.001e-6),end
missed=0;
best=-inf;
basic=-inf;
for i=1:numel(b.trials)
    trial=rowof(b.trials,i);
    assert(trial.steps<=cap && trial.after>=trial.before-1e-8)
    assert(trial.passed==(trial.gradient<=1e-5 && trial.slack<=1e-6))
    assert(trial.passed==strcmp(trial.stop,'tolerance'))
    missed=missed+~trial.passed;
    endpoint=trial.terminal;
    ratio=10*log10(endpoint.echo(:)./(1+endpoint.interference(:)));
    assert(max(abs(endpoint.per_target(:)-ratio))<1e-8)
    assert(abs(min(ratio)-trial.after)<1e-8)
    if i<=4 && trial.after>basic
        basic=trial.after;basic_count=trial.terminal.offset_count;
    end
    if trial.after>best,best=trial.after;winner=trial;end
end
gain=best-basic;
escape=double(basic_count<k && basic<=0 && best>0);
assert(numel(b.trials)==4+numel(b.warmups))
assert(strcmp(winner.start,b.selected))
final=winner;
if ~isempty(b.refinement)
    final=b.refinement;
    assert(~winner.passed && abs(final.before-best)<1e-8)
    assert(final.steps<=min(5000,4*cap))
    assert(final.after>=best-1e-8)
end
assert(abs(final.after-z.worst)<1e-8)
assert(c.passed==final.passed && abs(final.gradient-c.gradient)<1e-9)
assert(abs(b.trace(end,2)-final.after)<1e-8 && all(diff(b.trace(:,2))>=-1e-8))
assert(abs(winner.before-b.trace(1,2))<1e-8)
assert(b.initial_db(end)<=best+1e-8 && all(diff(b.initial_db)>=0))
for j=1:numel(b.warmups)
    warm=rowof(b.warmups,j);
    follow=rowof(b.trials,j+4);
    assert(numel(unique(warm.schedule))==k && warm.steps<=cap)
    assert(follow.before>=warm.after-1e-8)
    assert(warm.after>=warm.before-1e-8)
end
probe_err=0;
for i=0:3
    if i==0
        start=0;
        target=b.first_db;
    else
        start=b.initial_ids(i);
        trial=rowof(b.trials,i);
        target=trial.before;
        assert(strcmp(trial.start,sprintf('screen-%d',start)))
    end
    state=advance((k*S+M+N)*start+k*S);
    phases=zeros(M+N,1);
    for r=1:M+N
        % Schrage's recurrence uses a quotient and a remainder.
        state=16807*mod(state,127773)-2836*floor(state/127773);
        if state<0,state=state+2147483647;end
        phases(r)=state;
    end
    v=exp(2i*pi*(phases/2147483647));
    [~,~,~,~,test]=direct(A,D,v(1:M),v(M+1:end),eta);
    probe_err=max(probe_err,abs(target-min(max(test,[],2))));
end
control_err=0;
if g
    m=s.ms1(1);n=s.ms2(1);
    r=exp(-1i*pi*(0:m-1).^2/(3*g));
    h=exp(1i*pi*(0:n-1).^2/(3*g));
    [~,~,~,~,test]=direct(A,D,kron(r,r).',kron(h,h).',eta);
    select=floor(ang*g+.5+1e-13)*[g+1;1];
    nominal=test((1:k).'+select*k);
    assert(isequal(select,b.controls.analytic.schedule(:)))
    control_err=max([abs(nominal-b.controls.analytic.per_target(:));...
                     abs(max(test,[],2)-b.controls.assigned.per_target(:))]);
    assert(min(max(test,[],2))<=best+1e-7)
else
    assert(isempty(b.controls) && S==1)
end
errors=[target_err decision_err power_err inter_err abs(gradient-c.gradient)...
        abs(slack-c.slack) probe_err control_err];
end


function [W,F,E,I,Y]=direct(A,D,p,t,eta)
W=zeros(size(A,2),size(D,2));
for j=1:size(D,2)
    h=ones(size(p));h(D(:,j))=t;
    W(:,j)=p.*h;
end
F=A*W;
E=eta*abs(F).^4;
I=zeros(size(E));
for i=1:size(A,1)
    I(i,:)=sum(E((1:size(A,1))~=i,:),1);
end
Y=10*log10(E./(1+I));
end

function row=replace_starts(b)
% A retrospective four-branch comparison. Keep the highest screened start
% and the chirp. Replace the lowest-ranked random start(s) by the matched
% branches. Exclude further winner-specific correction in both arms.
n=numel(b.warmups);
assert(n==1 || n==2)
original=-inf;replacement=-inf;
basecalls=0;
matchedcalls=1; % additional score matrix for deriving the assignment
for i=1:numel(b.trials)
    t=rowof(b.trials,i);
    if i<=4
        original=max(original,t.after);
        basecalls=basecalls+t.calls;
    end
    if i<=3-n || i>=4
        replacement=max(replacement,t.after);
        matchedcalls=matchedcalls+t.calls;
    end
end
for i=1:n
    warm=rowof(b.warmups,i);
    matchedcalls=matchedcalls+warm.calls;
end
row=[original replacement basecalls matchedcalls];
end


function report=compare_budget(data)
assert(~isempty(data))
delta=data(:,4)-data(:,3);
eps=1e-7;
report=struct('eligible',numel(delta),'won',sum(delta>eps),'lost',sum(delta< -eps),...
    'tied',sum(abs(delta)<=eps),'median_gain_db',median(delta),'average_gain_db',mean(delta),...
    'worst_db',min(delta),'best_db',max(delta),'original_calls',sum(data(:,5)),...
    'matched_calls',sum(data(:,6)),'wins_no_more_calls',sum(delta>eps & data(:,6)<=data(:,5)),...
    'rows',data);
end
