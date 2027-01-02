function report = verify_variations(folder,extra,crossfile)
%VERIFY_VARIATIONS Independently score parameter trials in base MATLAB.
% From the root directory, use addpath('variations') followed by
% r = verify_variations('variations/results')
% To verify a frozen comparison:
% r = verify_variations('variations/results','variations/extra','variations/cross.json')
% A second argument alone checks the optional terminal equation solve.
% Use a three-argument call with power.json as the last argument for the
% single-power corrections and the larger set of frozen comparators.
% This reads controls and numerical inputs. It never reads a plot.
if nargin==3
    report=verify_expansion(folder,extra,crossfile);
    return
end
if nargin==2
    report=verify_tightening(folder,extra);
    return
end
if nargin==0, folder=fullfile(fileparts(mfilename('fullpath')),'results'); end
index=jsondecode(fileread(fullfile(folder,'index.json')));
names=fieldnames(index.studies);
assert(~isempty(names))
report=struct();
for i=1:numel(names)
    key=names{i};
    assert(ismember(string(key),["hotspot","coop","ma","isac","comm","sense"]))
    d=jsondecode(fileread(fullfile(folder,[key '.json'])));
    assert(strcmp(d.study,key) && strcmp(d.format,'wireless-parameter-trial-v1'))
    assert(strcmp(d.base,'348bf572fa31214f598a78eb52a5963dff88cd02'))
    x=d.values(:);
    assert(~isempty(x) && numel(x)<=5 && all(diff(x)>0) && all(isfinite(x)))
    r=d.payload.rows;
    e=d.payload.evidence;
    switch key
        case 'hotspot'
            stats=hotspot_check(e,r,x);
        case 'coop'
            stats=satellite_check(e,r,x);
        case 'ma'
            stats=position_check(e,r,x);
        case 'isac'
            stats=isac_check(e,r,x);
        case 'comm'
            stats=communication_check(e,r,x);
        case 'sense'
            stats=sensing_check(e,r,x);
    end
    stats.rows=numel(r);
    stats.settings=numel(x);
    report.(key)=stats;
    fprintf('%s, %d rows checked in MATLAB\n',key,numel(r))
end
end

function v=pick(items,i)
if iscell(items), v=items{i}; else, v=items(i); end
end

function z=complexvec(q)
assert(size(q,2)==2)
z=complex(q(:,1),q(:,2));
end

function err=match(a,b,tol)
assert(numel(a)==numel(b) && ~isempty(a))
assert(all(isfinite(a(:))) && all(isfinite(b(:))))
err=max(abs(a(:)-b(:)));
assert(isfinite(err) && err<=tol,'Numerical error %.12g (limit %.12g)',err,tol)
end

function [score,margin]=protected(C,item,budget,noise,target)
p=item.prices(:);
V=complex(item.V.real,item.V.imag);
assert(min(p)>0 && abs(sum(p)-1)<1e-12 && min(budget)>0 && ...
       max(abs(vecnorm(V)-1))<1e-12)
W=V.*sqrt(budget(:).');
S=noise*eye(16);
G=zeros(15);
for i=1:15
    S=S+p(i)*C(:,:,i);
    G(i,:)=real(diag(W'*C(:,:,i)*W)).';
end
score=diag(G)./(noise+sum(G-diag(diag(G)),2));
margin=inf;
for i=1:15
    D=S-(1+1/target)*p(i)*C(:,:,i);
    margin=min(margin,min(real(eig((D+D')/2))));
end
assert(margin>0 && min(score)>0)
end

function out=hotspot_check(e,r,x)
H=complex(e.mean(:,:,1),e.mean(:,:,2));
assert(isequal(size(H),[15 16]) && numel(r)==numel(x))
C=zeros(16,16,15);
for i=1:15
    C(:,:,i)=H(i,:)'*H(i,:)+diag(e.variance(i,:));
end
err=0;
slack=inf;
for i=1:numel(x)+1
    if i<=numel(x)
        w=pick(e.witnesses,i);
        nu=1/x(i);
        assert(w.watts==x(i))
    else
        w=e.noiseless;
        nu=0;
    end
    assert(abs(sum(w.shares)-1)<1e-12)
    [s,g]=protected(C,w,w.shares,nu,w.upper);
    assert(min(s)>w.lower && max(s)<w.upper)
    slack=min(slack,g);
    if i<=numel(x)
        row=pick(r,i);
        err=max(err,match(10*log10(min(s)),row.direct,1e-8));
        vals=zeros(size(x));
        for j=1:numel(x)
            trial=pick(e.witnesses,j);
            % Cross-evaluation needs only the actual powers and directions.
            W=complex(trial.V.real,trial.V.imag).*sqrt(trial.shares(:).');
            got=zeros(15,1);
            for k=1:15
                v=real(diag(W'*C(:,:,k)*W));
                den=v; den(k)=0;
                got(k)=v(k)/(nu+sum(den));
            end
            t=pick(row.details.candidates,j);
            assert(t.origin==x(j))
            err=max(err,match(got,t.per_user,1e-8));
            vals(j)=10*log10(min(got));
        end
        err=max(err,match(row.best,max(vals),1e-8));
    end
end
one=pick(e.inverse,1);
three=pick(e.inverse,2);
assert(one.target_db==1 && three.target_db==3 && ~three.feasible && e.noiseless.upper<10^.3)
[s,g]=protected(C,one,one.watts,1/one.lower_W,10^.1);
% The dual equation used 1/L. The actual power vector requires unit noise.
W=complex(one.V.real,one.V.imag).*sqrt(one.watts(:).');
floor=inf;
for i=1:15
    v=real(diag(W'*C(:,:,i)*W));
    s=v(i); v(i)=0;
    floor=min(floor,s/(1+sum(v)));
end
assert(floor>10^.1 && abs(sum(one.watts)-one.upper_W)<1e-9)
assert(one.lower_W<one.upper_W && one.upper_W-one.lower_W<=1e-6)
out=struct('max_error',err,'minimum_slack',min(slack,g),'power_witness_sinr',floor);
end

function out=position_check(e,r,x)
assert(e.kappa==100 && e.n==6 && e.m==5 && e.slots==10 && numel(r)==2*numel(x))
z=reshape(complex(e.real(:),e.imag(:)),[5,6,10,2]);
slow=0; fast=0; count=0;
for i=1:numel(r)
    row=pick(r,i); d=row.details;
    p=10^((row.x-30)/10);
    assert(abs(p-d.watts)<1e-12)
    ref=zeros(2,1); picked=ref;
    for g=1:2
        u=squeeze(e.folded(g,:,:));
        beta=e.gain(g,:);
        c=pick(d.cases,g);
        chosen=[];
        for j=1:numel(r)
            cand=pick(r,j);
            if ~strcmp(cand.method,row.method),continue,end
            a=pick(cand.details.cases,g);
            value=surrogate(row.method,a.t,u,beta,p);
            offered=c.slow_by_origin(x==cand.x);
            slow=max(slow,match(value,offered,2e-7));
            if cand.x==row.x,ref(g)=value;end
            if cand.x==row.origins(g),picked(g)=value;chosen=a.t;end
        end
        assert(~isempty(chosen))
        slow=max(slow,match(picked(g),max(c.slow_by_origin),2e-7));
        for j=1:3
            if j==1,T=c.coordinate.t; draws=d.initial_draws;
            elseif j==2,T=c.t;draws=d.direct_draws;
            else,T=chosen;draws=d.best_draws;
            end
            assert(all(abs(T)<= [3 2]+1e-8,'all'))
            for k=1:5
                assert(all(vecnorm(T(k+1:end,:)-T(k,:),2,2)>=.5-1e-8))
            end
            direct=exp(2i*pi*(T*u.')).*sqrt(100*beta);
            for l=1:10
                H=(direct+z(:,:,l,g).')/sqrt(101);
                G=H'*H;
                if strcmp(row.method,'ZF')
                    vals=p/5./real(diag(G\eye(5)));
                else
                    ratios=abs(G).^2;
                    vals=diag(ratios)./(real(trace(G))/p+sum(ratios-diag(diag(ratios)),2));
                end
                fast=max(fast,match(sum(log2(1+vals)),draws(g,l),2e-7));
                count=count+1;
            end
        end
    end
    slow=max(slow,match([mean(ref),mean(picked)],[row.direct,row.best],2e-7));
    fast=max(fast,match([mean(d.initial_draws,'all'),mean(d.direct_draws,'all'),...
        mean(d.best_draws,'all')],[d.initial_fast,d.direct_fast,d.best_fast],2e-7));
end
out=struct('slow_error',slow,'fast_error',fast,'slot_checks',count);
end

function score=surrogate(mode,T,U,beta,p)
h=exp(2i*pi*(T*U.'));
g=p*beta(:);
K=100; q=100/101;
if strcmp(mode,'ZF')
    gram=q/6*(h'*h)+eye(5)/(1+K);
    s=g/5./real(diag(gram\eye(5)));
else
    c=6*(2*K+1)/(K+1)^2;
    G=(g*g.').*(c+q^2*abs(h'*h).^2);
    s=g.^2*(36+c)./(6*sum(g)+sum(G-diag(diag(G)),2));
end
score=sum(log2(1+s));
end

function [H,B]=panel(point,angles,n,offset)
[a,b]=ndgrid(-45:18:45,-180:36:180);
r=a(:); s=b(:);
world=[point.directions;cosd(s).*cosd(r),sind(s).*cosd(r),sind(r)];
v=world.';
for index=1:3
    axes={[2 3],[3 1],[1 2]};
    k=axes{index};
    u=angles(index);
    v(k,:)=[cos(u),sin(u);-sin(u),cos(u)]*v(k,:);
end
ii=(0:n*n-1)';
loc=[mod(ii,n) floor(ii/n)]-(n-1)/2;
phase=.5*loc*v(1:2,:)+offset*world(:,1).'/.1;
field=sqrt(6)*max(v(3,:),0).*exp(2i*pi*phase);
a=complexvec(point.gains);
H=[field(:,1:2)*a(1:2),field(:,3:4)*a(3:4),field(:,7:end)];
B=field(:,5:6);
end

function out=isac_check(e,r,x)
assert(numel(r)==numel(x) && e.setting==42 && isequal(e.seeds(:),[1;2]))
R=zeros(numel(x),2); E=R; err=0;
for i=1:numel(x)
    a=pick(e.runs,i);
    for u=1:2
        p=pick(e.paths,u);
        d=pick(a.samples,u);
        W=reshape(complexvec(d.W),6,4).';
        phi=complexvec(d.phase);
        t=d.angles(:);
        assert(abs(norm(W,'fro')^2-1)<1e-9 && max(abs(abs(phi)-1))<1e-9 && ...
               all(abs(t)<=pi/2+1e-10))
        [H,U]=panel(p.bs,t(1:3),2,0);
        [G,V]=panel(p.ris,t(4:6),6,10);
        channel=H+U*diag(complexvec(p.bridge))*V'*(phi.*G);
        S=abs(channel'*W).^2;
        rate=0;
        for k=1:2
            other=S(k,:); other(k)=0;
            rate=rate+log2(1+S(k,k)/(.001+sum(other)));
        end
        actual=sum(S(3:end,:),2);
        target=zeros(66,1);
        target([41,58])=1;
        nmse=norm(target-actual*((actual'*target)/(actual'*actual)))^2/2;
        R(i,u)=rate; E(i,u)=nmse;
        err=max(err,match([rate,nmse,rate-x(i)*nmse],...
            [d.newton.rate,d.newton.nmse,d.newton.utility],3e-7));
    end
end
for i=1:numel(x)
    row=pick(r,i);
    assert(row.x==x(i))
    v=R-x(i)*E;
    k1=find(x==row.origins(1)); k2=find(x==row.origins(2));
    best=[v(k1,1),v(k2,2)];
    err=max(err,match(best,max(v,[],1),3e-7));
    err=max(err,match([mean(v(i,:)),mean(best)],[row.direct,row.best],3e-7));
    err=max(err,match([mean(R(i,:)),mean(E(i,:)),mean([R(k1,1),R(k2,2)]),...
        mean([E(k1,1),E(k2,2)])],[row.details.direct_rate,row.details.direct_nmse,...
        row.details.best_rate,row.details.best_nmse],3e-7));
end
out=struct('max_error',err,'pattern_samples',132*numel(x));
end

function out=communication_check(e,r,x)
assert(e.starts==6000 && e.steps==32 && numel(r)==2*numel(x))
err=0; n=0;
for i=1:numel(r)
    row=pick(r,i);
    u=linspace(-row.x,row.x,4).';
    mm=pi/sqrt(2)*[cosd(u),sind(u)]*[0 1 0 1;0 0 1 1];
    A=exp(1i*mm);
    active=strcmp(row.method,'Sliding');
    P=-inf;chosen=-inf;own=-inf; count=0;
    for j=1:numel(e.pool)
        word=pick(e.pool,j);
        v=exp(1i*word.phase(:));
        if ~active && numel(v)==5,continue,end
        if numel(v)==5, W=v(1:4).*(ones(4)+(v(5)-1)*eye(4));
        else, W=v(1:4);end
        if active && size(W,2)==1, W=repmat(W,1,4);end
        snr=.01*abs(A*W).^2;
        q=max(snr,[],2);
        count=count+1;
        rec=pick(row.details.candidates,count);
        assert(strcmp(rec.id,word.id) && word.x==rec.origin)
        err=max(err,match(q,rec.user,1e-9));
        for k=1:4
            err=max(err,match(snr(k,1+rec.stops(k)),q(k),1e-9));
        end
        P=max(P,min(q));
        if strcmp(word.id,row.details.winner), chosen=min(q); end
        if strcmp(word.id,row.details.own), own=min(q); end
        n=n+1;
    end
    err=max(err,match([P,chosen,own],[row.best,row.best,row.direct],1e-9));
    assert(row.best<=row.details.pair_upper+1e-9 && row.details.pair_upper<=.16+1e-9)
end
out=struct('max_error',err,'rescored',n);
end

function out=satellite_check(e,r,x)
% The coordinate construction follows replay/origins/coop/propagation/check_wave.m.
prior=path;
restore=onCleanup(@()path(prior));
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'replay','origins','coop'),'-begin')
s=e.fixed;
assert(s.leo_db==20 && s.ground_db==10 && s.power==50 && s.cells==25 && ...
       s.single==0 && s.signed && numel(r)==numel(x))
[X,orientation,~]=build(s,'sphere');
assert(orientation<1e-6)
n=0;fail=0;peak=zeros(1,4);
for i=1:numel(x)
    row=pick(r,i);
    d=row.details;
    keep=-inf; hi=-inf;
    assert(row.x==x(i))
    for j=0:numel(d.choices)
        if j==0,point=d.no_ris;else,point=pick(d.choices,j);end
        if isfield(point,'error')
            fail=fail+1;
            continue
        end
        target=x(i);
        source=pick(r,find(x==point.source));
        theta=source.details.phase_rad;
        held=strcmp(point.kind,'held');
        if held
            original=pick(source.details.choices,1);
            control=original;
            control.coeff=point.factor*original.coeff;
            limit=point.source;
        else
            control=point;
            limit=target;
        end
        [a,p,gt,upper]=active(X,s,limit,theta,control,j==0);
        local=[match(a,point.per_user,5e-4),match(p,point.power,5e-4),...
               match(gt,point.gt,1e-5),0];
        if ~held
            local(4)=match(upper,point.upper,5e-4);
        end
        assert(max(p)<50+5e-4 && gt<target+1e-5)
        n=n+1;
        peak=max(peak,local);
        if j==0,continue,end
        if j==1,match(min(a),row.direct,5e-4);end
        if strcmp(point.kind,d.selected) && point.source==row.origins
            keep=min(a);
        end
        hi=max(hi,min(a));
    end
    match(keep,row.best,5e-4);
    match(hi,row.best,5e-4);
end
assert(fail==e.failed_retunings)
out=struct('max_error',peak,'points',n,'failed_retunings',fail,'orientation',orientation);
end

function [a,power,gt,bound]=active(x,s,limit,theta,c,off)
K=10^(s.leo_db/10);
A=10^(s.ground_db/10);
rv=.004/(1+A)*(~off);
M=s.cells;
r=sqrt(rv*A)*x.r.*exp(1i*theta);
geo=sqrt(1000/1001*x.gn).*x.gd+sqrt(1000/1001*x.gr_gain).*sum(x.gr.*r,2);
z=1+abs(geo).^2+(x.gn+x.gr_gain*M*rv*(A+1001))/1001;
price=c.t(:)./z;
rho=c.rho(:); P=c.coeff;
assert(isequal(size(P),[3 6]) && min(P,[],'all')>=0 && ...
       min([price;rho])>=0 && abs(sum(rho)-1)<1e-8 && abs(sum(c.t)-1)<1e-8)
signal=zeros(6,1); power=zeros(3,1); gt=0; frac=0;
for j=1:3
    T=x.ng(j)/(1+K)*(eye(16)+K*x.t(j,:).'*conj(x.t(j,:)));
    R=rho(j+1)*eye(16)/s.power+rho(1)*T/limit;
    Q=zeros(16,16,6); H=zeros(16,6);
    for u=1:6
        av=x.nr(j,u)/(1+K);
        S=sqrt(K*av)*reshape(x.a(j,u,:),16,1)*reshape(x.b(j,u,:),1,M);
        h=sqrt(K*x.nn(j,u)/(1+K))*reshape(x.d(j,u,:),16,1)+S*r(u,:).';
        H(:,u)=h;
        f=x.nn(j,u)/(1+K)+av*M*rv*(1+A);
        Q(:,:,u)=h*h'+rv*(S*S')+f*eye(16);
        R=R+price(u)*Q(:,:,u);
    end
    V=R\H;
    V=V./vecnorm(V);
    for u=1:6
        w=V(:,u);
        leak=real(w'*T*w);
        desired=abs(H(:,u)'*w)^2;
        cost=real(w'*R*w);
        frac=max(frac,price(u)*desired/cost);
        for k=1:6
            z(k)=z(k)+P(j,u)*real(w'*Q(:,:,k)*w);
        end
        signal(u)=signal(u)+P(j,u)*desired;
        power(j)=power(j)+P(j,u)*real(w'*w);
        gt=gt+P(j,u)*leak;
    end
end
assert(frac>0 && frac<1 && all(z>signal))
a=signal./(z-signal); bound=frac/(1-frac);
end

function [x,err,excess]=build(s,profile)
% Reuse only gains. Form every specular link from actual element offsets.
x=six_links(s);
old=x;
if s.single==0
    sat=[-2.5 0 2.5];
    n=4;
    m=4;
else
    sat=s.single;
    if isfield(s,'antenna_rows'), n=4; m=12; else, n=6; m=8; end
end
latitude=[-2 -2 0 0 2 2];
longitude=[102 100 100 102 102 100];
geo=cart(0,100,36000000);
gt=cart(0,100,0);
excess=0;
for u=1:6
    user=cart(latitude(u),longitude(u),0);
    p=cart(latitude(u),longitude(u)+.001,0);
    qr=array(user-p,[0;0;1],5,s.cells/5);
    if strcmp(profile,'scalar')
        qr=-qr;
        leg=repmat(norm(p-user),1,s.cells);
    else
        if strcmp(profile,'center'), qr=qr-mean(qr,2); end
        leg=vecnorm(user-p-qr);
    end
    excess=max(excess,max(leg)-norm(p-user));
    x.r(u,:)=rot(leg);
    x.gd(u)=rot(norm(geo-user));
    x.gr(u,:)=rot(norm(geo-p))*local(geo-p,qr);
    for j=1:numel(sat)
        a=cart(sat(j),100,550000);
        qt=.25*array(-a,[1;0;0],n,m);
        x.d(j,u,:)=rot(norm(user-a))*local(user-a,qt);
        x.a(j,u,:)=rot(norm(p-a))*local(p-a,qt);
        x.t(j,:)=rot(norm(gt-a))*local(gt-a,qt);
        x.b(j,u,:)=local(a-p,qr);
    end
end
err=max([max(abs(x.a-old.a),[],'all'),max(abs(x.d-old.d),[],'all'),...
         max(abs(x.t-old.t),[],'all'),max(abs(x.gd-conj(old.gd)))]);
if strcmp(profile,'sphere')
    err=max([err,max(abs(x.b-conj(old.b)),[],'all'),max(abs(x.gr-conj(old.gr)),[],'all')]);
elseif strcmp(profile,'scalar')
    err=max([err,max(abs(x.b-old.b),[],'all'),max(abs(x.r-old.r),[],'all')]);
end
end

function y=local(v,q)
y=rot(-(v.'/norm(v))*q);
end

function z=rot(d)
z=exp(1i*(80*pi)*d);
end

function p=cart(lat,lon,h)
p=(6378000+h)*[cosd(lat)*cosd(lon);cosd(lat)*sind(lon);sind(lat)];
end

function q=array(v,seed,n,m)
normal=v/norm(v);
e1=cross(normal,cross(seed,normal));
e1=e1/norm(e1);
e2=cross(normal,e1);
ix=0:n*m-1;
q=e1*floor(ix/m)+e2*mod(ix,m);
end


function [A,ids,noise]=echo_design()
t=(0:399);
[a,b]=ndgrid([0 45 90],[30 50 70]);
U=[cosd(a(:)).*sind(b(:)),sind(a(:)).*sind(b(:))];
A=exp((2i*pi/3)*U*[floor(t/20);mod(t,20)]);
ids=zeros(25,256);
for j=0:24
    ids(j+1,:)=1+20*(floor(j/5)+floor((0:255)/16))+mod(j,5)+mod(0:255,16);
end
noise=[10^(-73.88/10) (.04*.0016)^2/.001];
end

function output=verify_tightening(folder,file)
% Check every terminal candidate, including starts that did not win.
data=jsondecode(fileread(fullfile(folder,'sense.json')));
e=data.payload.evidence;
sweep=jsondecode(fileread(file));
[A,ids,noise]=echo_design();
pool=cell(1,numel(e.pool));
for i=1:numel(pool)
    s=pick(e.pool,i);
    pool{i}=echo_matrix(A,ids,s.phase,s.echo);
end
[z,y,parts]=check_band(pool,e.band,noise);
zz=[1/(noise(2)*10^.5),1/(noise(1)*10^(-1.5))];
yy=[min(oracle(pool,zz(1))),min(oracle(pool,zz(2)))];
assert(e.robust.chord.used && numel(sweep.entries)==numel(pool))
for j=1:numel(pool),cover(pool{j},zz,yy);end
score_change=zeros(1,numel(pool));
residual=zeros(1,numel(pool));
status=zeros(1,numel(pool));
errs=zeros(1,4);
field_err=0;
for j=1:numel(pool)
    t=pick(e.robust.trials,j);
    a=pick(sweep.entries,j);
    if isfield(t,'continuation') && strcmp(t.continuation.status,'computed')
        q=t.continuation;
        assert(strcmp(a.from_stage,'continuation'))
    else
        q=t.correction;
        assert(strcmp(a.from_stage,'correction'))
    end
    assert(a.index==j-1 && a.prior_positive==q.record.positive_tangent)
    match(a.prior_residual,q.record.residual,1e-16);
    match(a.prior_loss_db,q.proof.worst_db,1e-11);
    match(a.proof.stops,q.proof.stops,0);
    [E,er]=echo_matrix(A,ids,a.record.phase,a.echo);
    field_err=max(field_err,er);
    [db,~]=fixed_loss(E,z,y,a.proof.stops);
    match(db,a.proof.worst_db,1e-7);
    score_change(j)=db-a.prior_loss_db;
    v=curvature(A,ids,a.proof.stops,zz,yy,a.record);
    errs=max(errs,v(1:4));
    status(j)=v(5);
    residual(j)=v(6);
end
output=struct('starts',numel(pool),'parts',parts,'positive',sum(status),...
    'max_residual',max(residual),'max_score_change_db',max(abs(score_change)),...
    'curvature_checks',errs,'field_scaled_error',field_err);
end

function result=verify_expansion(folder,more,file)
% Freeze both original and robust controls before increasing the reference.
a=jsondecode(fileread(fullfile(folder,'sense.json')));
b=jsondecode(fileread(fullfile(more,'sense.json')));
q=jsondecode(fileread(file));
if isfield(q,'scope')
    assert(strcmp(q.scope,'power_correction'))
    corrections=q;
    q=corrections.comparison;
end
assert(isempty(intersect(a.values,b.values)) && numel(q.frozen)==4)
assert(isequal(a.payload.evidence.scene,b.payload.evidence.scene))
[A,ids,noise]=echo_design();
E={a.payload.evidence,b.payload.evidence};
pool={};
err=0;
for j=1:2
    for i=1:numel(E{j}.pool)
        p=pick(E{j}.pool,i);
        [v,diff]=echo_matrix(A,ids,p.phase,p.echo);
        pool{end+1}=v; %#ok<AGROW>
        err=max(err,diff);
    end
end
if exist('corrections','var')
    [pool,detail]=power_cases(A,ids,noise,E,pool,corrections);
end
assert(numel(pool)==q.n_controls)
[z,y,pieces]=check_band(pool,q.reference_band,noise);
scores=zeros(2,2);
for j=1:2
    u=E{j}.robust;
    for i=1:2
        f=pick(q.frozen,(j-1)*2+i);
        assert(f.group==j-1)
        if i==1
            idx=u.reference_index;
            original=pick(u.fixed_reference,idx+1);
            source=pick(E{j}.pool,idx+1);
            phase=source.phase;power=source.echo;
            label='reference';
        else
            idx=u.final.start;
            original=u.final.proof;
            label=u.final.stage;
            state=pick(u.trials,idx+1);
            switch label
                case 'smooth'
                    phase=state.phase; power=state.echo;
                case 'newton'
                    phase=state.correction.record.phase;power=state.correction.echo;
                case 'continuation'
                    phase=state.continuation.record.phase;power=state.continuation.echo;
                otherwise
                    error('Unrecognized design')
            end
        end
        assert(idx==f.index && strcmp(label,f.stage))
        match(f.expanded.stops,original.stops,0);
        match(f.old_loss,original.worst_db,1e-9);
        [v,diff]=echo_matrix(A,ids,phase,power);
        err=max(err,diff);
        [g,~]=fixed_loss(v,z,y,original.stops);
        scores(j,i)=g;
        err=max(err,match(g,f.expanded.worst_db,1e-7));
        assert(g>=original.worst_db-1e-7)
    end
end
if exist('corrections','var')
    v=corrections.rebalanced;
    assert(numel(v)==2*q.chord.used)
    res=zeros(1,numel(v)); good=0;
    if q.chord.used
        zz=[1/(noise(2)*10^.5),1/(noise(1)*10^(-1.5))];
        yy=[min(oracle(pool,zz(1))),min(oracle(pool,zz(2)))];
        for a=1:numel(pool),cover(pool{a},zz,yy);end
        for j=1:2
            p=pick(v,j); original=E{j}.robust.final.proof;
            match(p.proof.stops,original.stops,0);
            [M,e]=echo_matrix(A,ids,p.record.phase,p.echo);
            err=max(err,e);
            [db,~]=fixed_loss(M,z,y,p.proof.stops);
            err=max(err,match(db,p.proof.worst_db,1e-7));
            w=curvature(A,ids,p.proof.stops,zz,yy,p.record);
            good=good+w(5);
            res(j)=db;
            err=max([err,w(1:4)]);
        end
    end
    result=struct('groups',2,'controls',numel(pool),'reference_pieces',pieces,...
        'frozen_db',scores,'rebalanced_db',res,'rebalanced_positive',good,...
        'max_discrepancy',err,'power',detail);
    return
end
% Allow the comparator to reselect its best phase and positions separately.
best=inf;
for i=1:numel(pool)
    [~,~,val]=fixed_loss(pool{i},z,y,q.reselect_reference.proof.stops);
    best=min(best,val);
end
[measured,ok]=fixed_loss(pool{q.reselect_reference.index+1},z,y,q.reselect_reference.proof.stops);
assert(ok)
err=max(err,match([best measured],q.reselect_reference.proof.worst_db*[1 1],1e-7));
result=struct('groups',2,'controls',numel(pool),'reference_pieces',pieces,...
    'frozen_db',scores,'reselected_db',best,'max_discrepancy',err);
end

function [pool,detail]=power_cases(A,ids,noise,E,pool,fixes)
old={};
for j=1:2
    for k=1:numel(E{j}.pool)
        old{end+1}=pick(E{j}.pool,k); %#ok<AGROW>
    end
end
n=numel(old);
assert(numel(fixes.renewed)==n)
values=zeros(n,1);
threshold=zeros(n,1);
failed=[];
accepted=false(n,1);
stored=zeros(n,1);
residual=zeros(n,1);
peak=0; errors=zeros(1,4);
for j=1:n
    orig=old{j};
    z=1/(noise(1+strcmp(orig.law,'archive'))*10^((orig.x-30)/10));
    values(j)=-10*log10(oracle(pool(j),z));
    match(values(j),orig.solver.worst_db,1e-7);
    threshold(j)=orig.solver.worst_db;
    if ~orig.solver.passed, failed(end+1)=j;end %#ok<AGROW>
    item=pick(fixes.renewed,j);
    [M,score,e]=power_value(A,ids,z,item,item.record.phase);
    match(orig.solver.schedule,item.score.stops,0);
    w=curvature(A,ids,item.score.stops,z,1,item.record);
    errors=max(errors,w(1:4));
    peak=max(peak,e);
    pool{end+1}=M; %#ok<AGROW>
    accepted(j)=w(5)>0;
    residual(j)=w(6);
    stored(j)=score;
end
assert(numel(failed)==numel(fixes.restarts))
more=zeros(1,numel(failed));
for j=1:numel(failed)
    a=pick(fixes.restarts,j);
    i=failed(j);
    assert(a.index==i-1)
    orig=old{i};
    z=1/(noise(1+strcmp(orig.law,'archive'))*10^((orig.x-30)/10));
    [M,score,e]=power_value(A,ids,z,a,a.phase);
    assert(score>=values(i)-1e-7)
    peak=max(peak,e);
    threshold(i)=max(threshold(i),a.score.value);
    more(j)=score;
    pool{end+1}=M; %#ok<AGROW>
end
first=sum(accepted);
needed=find(~accepted | stored<threshold-1e-8);
assert(numel(fixes.recovered)==numel(needed))
for j=1:numel(needed)
    a=pick(fixes.recovered,j);
    i=needed(j);
    assert(a.index==i-1)
    orig=old{i};
    z=1/(noise(1+strcmp(orig.law,'archive'))*10^((orig.x-30)/10));
    [M,score,e]=power_value(A,ids,z,a,a.record.phase);
    match(orig.solver.schedule,a.score.stops,0);
    w=curvature(A,ids,a.score.stops,z,1,a.record);
    errors=max(errors,w(1:4));
    pool{end+1}=M; %#ok<AGROW>
    peak=max(peak,e);
    accepted(i)=w(5)>0;
    residual(i)=w(6);
    stored(i)=score;
end
detail=struct('single_powers',n,'positive_before_fallback',first,...
    'positive_after_fallback',sum(accepted),'above_prior',sum(stored>=threshold-1e-8),...
    'max_residual',max(residual),'max_errors',errors,'field_or_score_error',peak,...
    'original_db',values,'resumed_indices',failed-1,'resumed_db',more,'corrected_db',stored);
end

function [V,score,e]=power_value(A,ids,z,item,phase)
[V,d]=echo_matrix(A,ids,phase,item.echo);
G=(ones(9)-eye(9))*V;
Y=10*log10(V./(G+z));
best=max(Y,[],2);
actual=Y(sub2ind(size(Y),(1:9)',1+item.score.stops(:)));
score=min(best);
e=max([d,match(actual,best,1e-7),match(best,item.score.per_target,1e-7),...
    match(score,item.score.value,1e-7)]);
end

function out=sensing_check(e,r,x)
assert(numel(e.pool)==2*numel(x) && numel(r)==2*numel(x))
[A,ids,noise]=echo_design();
pool=cell(1,numel(e.pool)); field_err=0;
for i=1:numel(pool)
    q=pick(e.pool,i);
    [pool{i},err]=echo_matrix(A,ids,q.phase,q.echo);
    field_err=max(field_err,err);
end
err=0;
for i=1:numel(r)
    row=pick(r,i);
    label=1+strcmp(row.method,'archive');
    z=1/(noise(label)*10^((row.x-30)/10));
    y=oracle(pool,z);
    score=-10*log10(y);
    d=row.details;
    err=max(err,match(score,d.all_db,1e-7));
    err=max(err,match([score(d.own+1),score(d.winner+1),max(score)],...
              [row.direct,row.best,row.best],1e-7));
end
b=e.robust;
stats=zeros(1,5);
tested=0;
[zall,yall,piece_count]=check_band(pool,e.band,noise);
assert(numel(pool)==numel(b.fixed_reference) && numel(pool)==numel(b.trials))
baseline=zeros(1,numel(pool));
for i=1:numel(pool)
    fixed=pick(b.fixed_reference,i);
    [g,passed]=fixed_loss(pool{i},zall,yall,fixed.stops);
    assert(passed)
    err=max(err,match(g,fixed.worst_db,1e-7));
    baseline(i)=g;
end
err=max(err,match(min(baseline),baseline(1+b.reference_index),1e-7));
if b.chord.used
    zz=[1/(noise(2)*10^.5),1/(noise(1)*10^(-1.5))];
    yy=[min(oracle(pool,zz(1))),min(oracle(pool,zz(2)))];
    % Every reference lies above the chord joining the two extreme conditions.
    % As the fixed response is affine in inverse power, two ends suffice here.
    for i=1:numel(pool)
        cover(pool{i},zz,yy);
    end
end
best=inf;
winner=inf;
for i=1:numel(pool)
    trial=pick(b.trials,i);
    [F,delta]=echo_matrix(A,ids,trial.phase,trial.echo);
    field_err=max(field_err,delta);
    [g,tgt]=fixed_loss(F,zall,yall,trial.proof.stops);
    err=max(err,match(g,trial.proof.worst_db,1e-7));
    assert(tgt)
    best=min(best,g);
    chosen=i==b.final.start+1;
    if chosen && strcmp(b.final.stage,'smooth'), winner=g; end
    assert(isfield(trial,'correction')==b.chord.used)
    if ~b.chord.used,continue,end
    for method={'correction','continuation'}
        key=method{1};
        if ~isfield(trial,key),continue,end
        q=trial.(key);
        if ~isfield(q,'record'),continue,end
        [F,delta]=echo_matrix(A,ids,q.record.phase,q.echo);
        field_err=max(field_err,delta);
        match(q.proof.stops,trial.proof.stops,0);
        [g,~]=fixed_loss(F,zall,yall,trial.proof.stops);
        err=max(err,match(g,q.proof.worst_db,1e-7));
        best=min(best,g);
        if chosen && (strcmp(b.final.stage,key) || ...
                (strcmp(b.final.stage,'newton') && strcmp(key,'correction')))
            winner=g;
        end
        v=curvature(A,ids,trial.proof.stops,zz,yy,q.record);
        stats(1:4)=max(stats(1:4),v(1:4));
        stats(5)=stats(5)+v(5);
        tested=tested+1;
    end
end
source=pick(b.trials,b.final.start+1);
match(b.final.proof.stops,source.proof.stops,0);
err=max(err,match([winner,best],[1 1]*b.final.proof.worst_db,1e-7));
assert(best<=min(baseline)+1e-7)
out=struct('score_error',err,'field_scaled_error',field_err,'checked_curvatures',tested,...
    'curvature_checks',stats,'endpoint_reduction',b.chord.used,'checked_pieces',piece_count,...
    'fixed_loss_db',min(baseline),'new_loss_db',winner);
end

function [zall,yall,pieces]=check_band(pool,band,noise)
% Verify every line of the reference envelope using the rebuilt fields.
% For the lower bound, cover the interval by worst-target inequalities
% for EACH design. For the upper bound, use the nominated design and
% cover the interval separately for EACH target using its best stop.
laws={'single_PRI','archive'};
zall=[]; yall=[]; pieces=0;
for n=1:2
    law=band.laws.(laws{n});
    lo=15;
    for i=1:numel(law.pieces)
        q=pick(law.pieces,i);
        assert(abs(q.start_dbm-lo)<1e-9 && q.end_dbm>=lo-1e-9)
        lo=q.end_dbm;
        z=1./(noise(n)*10.^(([q.start_dbm,q.end_dbm]-30)/10));
        y=q.slope*z+q.offset;
        E=pool{q.word+1};
        D=(ones(9)-eye(9))*E;
        M=E(q.target+1,q.stop+1);
        assert(abs(q.slope*M-1)<1e-7 && abs(q.offset*M-D(q.target+1,q.stop+1)) ...
               <1e-7*max(1,D(q.target+1,q.stop+1)))
        assert(all(isfinite(y)) && all(y>0))
        for j=1:numel(pool)
            cover(pool{j},z,y);
        end
        for k=1:9
            u=D(k,:)+z(1)-(1+1e-8)*E(k,:)*y(1);
            v=D(k,:)+z(2)-(1+1e-8)*E(k,:)*y(2);
            % A stop satisfying both ends covers the whole interval.
            if any(u<=0 & v<=0),continue,end
            left=u<=0; right=v<=0;
            assert(any(left) && any(right))
            last=max(u(left)./(u(left)-v(left)));
            first=min(u(right)./(u(right)-v(right)));
            assert(first<=last+1e-11)
        end
        zall=[zall,z]; %#ok<AGROW>
        yall=[yall,min(oracle(pool,z(1))),min(oracle(pool,z(2)))]; %#ok<AGROW>
        assert(all(abs(yall(end-1:end)./y-1)<1e-7))
        pieces=pieces+1;
    end
    assert(abs(lo-35)<1e-9)
end
end

function [E,err]=echo_matrix(A,ids,phase,stored)
v=exp(1i*phase(:)); assert(numel(v)==656)
V=repmat(v(1:400),1,25);
for s=1:25
    j=ids(s,:);
    V(j,s)=V(j,s).*v(401:end);
end
E=abs(A*V).^4;
err=max(abs(E-stored)./max(1,abs(E)),[],'all');
assert(isfinite(err) && err<1e-7)
end

function y=oracle(pool,z)
y=zeros(numel(pool),1);
for u=1:numel(pool)
    E=pool{u};
    interference=(ones(9)-eye(9))*E;
    y(u)=max(min((interference+z)./E,[],2));
end
end

function cover(E,z,y)
% t=0 and t=1 correspond to the two extreme inverse-power conditions.
% For each target, intersect all its affine stop inequalities in t.
D=(ones(9)-eye(9))*E;
bounds=[];
for k=1:9
    a=0; b=1;
    f=D(k,:)+z(1)-(1-1e-8)*E(k,:)*y(1);
    g=D(k,:)+z(2)-(1-1e-8)*E(k,:)*y(2);
    for j=1:25
        if f(j)<0 && g(j)<0
            a=2; break
        elseif f(j)<0
            a=max(a,f(j)/(f(j)-g(j)));
        elseif g(j)<0
            b=min(b,f(j)/(f(j)-g(j)));
        end
    end
    if a<=b,bounds(end+1,:)=[a,b];end %#ok<AGROW>
end
assert(~isempty(bounds))
bounds=sortrows(bounds);
right=0;
for k=1:size(bounds,1)
    assert(bounds(k,1)<=right+1e-11)
    right=max(right,bounds(k,2));
end
assert(right>=1-1e-11)
end

function [db,passed,reselected]=fixed_loss(E,z,y,stops)
D=(ones(9)-eye(9))*E;
q=zeros(size(E));
for i=1:numel(z)
    q=max(q,(D+z(i))./(E*y(i)));
end
chosen=q(sub2ind(size(q),(1:9).',1+stops(:)));
db=10*log10(max(chosen));
reselected=10*log10(max(min(q,[],2)));
passed=abs(max(chosen)-max(min(q,[],2)))<1e-7*max(chosen);
end

function errs=curvature(A,ids,stops,z,y,q)
% First assemble the physical 400-dimensional Hessian of each slot.
% Map an overlaid cell's derivatives to both of its layer angles.
v=exp(1i*q.phase(:));
m=numel(z);
assert(ismember(m,[1,2]) && numel(y)==m)
J=zeros(9*m,656); H=zeros(656); f=zeros(9*m,1);
mu=q.multipliers(:);
for k=1:9
    a=ids(stops(k)+1,:);
    w=v(1:400);w(a)=w(a).*v(401:end);
    U=A.*w.';
    F=sum(U,2);
    P=abs(F).^2;
    gp=-2*imag(conj(F).*U);
    I=sum(P([1:k-1,k+1:9]).^2);
    gi=zeros(1,400); hi=zeros(400);
    for j=1:9
        u=U(j,:);
        hp=2*real(u'*u-diag(conj(F(j))*u));
        if j==k
            desired=hp;
        else
            gi=gi+2*P(j)*gp(j,:);
            hi=hi+2*(P(j)*hp+gp(j,:)'*gp(j,:));
        end
    end
    map=[1:400 a]; hp=desired; g=gp(k,:);
    for j=1:m
        index=m*(k-1)+j;
        den=I+z(j);
        grad=gi/den-2*g/P(k);
        J(index,:)=grad(map);
        f(index)=log(den/(P(k)^2*y(j)));
        B=hi/den-(gi'*gi)/den^2-2*hp/P(k)+2*(g'*g)/P(k)^2;
        H=H+mu(index)*B(map,map);
    end
end
J=J(:,2:end); H=H(2:end,2:end);
res=norm([J'*mu;1-sum(mu);f-q.level]);
dif=J(2:end,:)-J(1,:);
sv=svd(dif);
Z=null(dif);
assert(size(Z,2)==656-9*m)
C=Z'*((H+H')*.5)*Z;
minimum=min(eig((C+C')/2));
errs=[match(res,q.residual,1e-7),match(sv(end),q.min_singular,1e-7),...
    match(minimum,q.tangent_min,1e-7),abs(max(f)*10/log(10)-q.gap_db),0];
assert(errs(4)<1e-7)
if q.positive_tangent
    assert(res<1.1e-8 && min(mu)>1e-8 && sv(end)>1e-8)
    [~,flag]=chol((C+C')/2-1e-9*eye(size(C)));
    assert(flag==0)
    errs(5)=1;
end
errs(6)=res;
end
