function records=echo_design(ids,root,count,cap)
%ECHO_DESIGN Optimize independent slot assignments and shared phase surfaces.
%   records=echo_design(0) runs both gains at the nine-direction geometry.
%   ids are zero based in the joint main and preprint catalogue.
%   root specifies the strict sensing directory for a nonstandard checkout.
%   The last two arguments permit short verification runs.
if nargin<1,ids=0;end
if nargin<2 || isempty(root)
    chapter=fileparts(mfilename('fullpath'));
    repo=fileparts(fileparts(fileparts(chapter)));
    root=fullfile(repo,'strict','validation','mis-sensing-closed-20261229');
end
if nargin<3,count=6000;end
if nargin<4,cap=1350;end
assert(all(ismember(ids,0:149)) && numel(unique(ids))==numel(ids))
assert(isscalar(count)&&count>=3&&count<=6000&&mod(count,1)==0)
assert(isscalar(cap)&&cap>=1&&mod(cap,1)==0)
base=jsondecode(fileread(fullfile(root,'settings.json')));
extra=jsondecode(fileread(fullfile(root,'preprint','additional.json')));
assert(numel(base.points)==92 && numel(extra)==58)
records=cell(numel(ids),1);
for t=1:numel(ids)
    id=ids(t);
    if id<92,s=base.points(id+1);
    else,s=rmfield(extra(id-91),'key');end
    model=geometry(s);
    [starts,scores,stream]=screen(model,count);
    labels={'single_PRI','archive'};
    data=struct('index',id,'scene',s,'cursor',stream,'directions',model.xy,...
        'n_starts',count,'max_steps',cap,'designs',struct);
    for b=1:2
        data.designs.(labels{b})=optimize(model,b,starts,scores(:,b),cap);
    end
    records{t}=data;
end
end


function G=geometry(s)
m=s.ms1(1);n=s.ms2(1);gap=m-n;
assert(m>=n && n>0 && s.ms1(2)==m && s.ms2(2)==n)
[az,el]=ndgrid(points(s.Kphi,0,90),points(s.Ktheta,30,70));
xy=[sind(el(:)).*cosd(az(:)),sind(el(:)).*sind(az(:))];
M=m*m;N=n*n;S=(gap+1)^2;K=size(xy,1);
% All public indices increment the second coordinate first.
first=coords(m);second=coords(n);off=coords(gap+1);
D=1+second*[m;1]+(off*[m;1]).';
assert(all(D(:)>=1 & D(:)<=M) && size(unique(D.','rows'),1)==S)
A=exp((2i*pi/3)*(xy*first.'));
U=exp((2i*pi/3)*(xy*second.'));
V=exp((2i*pi/3)*(xy*off.'));
assert(max(abs(A(:,D(:))-reshape(reshape(U,K,N,1).*reshape(V,K,1,S),K,[])),[],'all')<1e-11)
eta=[10^(-73.88/10) (.04*.0016)^2/.001]*10^((s.power_dbm-30)/10);
G=struct('m',m,'n',n,'gap',gap,'M',M,'N',N,'S',S,'K',K,'xy',xy,...
         'first',first,'second',second,'off',off,'D',D,'A',A,'unit',U,'ramp',V,...
         'eta',eta,'I',eye(K),'opp',1-eye(K),'ix',(1:K).');
end


function z=points(n,a,b)
if n==1,z=(a+b)/2;else,z=linspace(a,b,n);end
end


function xy=coords(n)
j=(0:n*n-1).';
xy=[floor(j/n) mod(j,n)];
end


function [X,scores,stream]=screen(G,count)
% A serial double-precision recurrence is exact for these integers.
% Each multiplication is smaller than 16807 * 2^31.
n=G.M+G.N;
seed=241219071;
p=2147483647;
state=seed;
X=zeros(n,count);
skip=G.K*G.S;
for j=1:count
    for i=1:skip,state=mod(16807*state,p);end
    for i=1:n
        state=mod(16807*state,p);
        X(i,j)=state;
    end
end
stream=[seed skip X(1,1) X(end,1) X(end,end)];
X=(X/p)*(2*pi);
scores=zeros(count,2);
for a=1:48:count
    z=a:min(count,a+47);
    v=exp(1i*X(:,z));
    phi=v(1:G.M,:);theta=v(G.M+1:end,:);
    patch=reshape(phi(G.D(:),:),G.N,G.S,[]).*(reshape(theta,G.N,1,[])-1);
    base=reshape(G.A*phi,G.K,1,[]);
    wave=G.unit*reshape(patch,G.N,[]);
    F=base+G.ramp.*reshape(wave,G.K,G.S,[]);
    energy=reshape(abs(F).^4,G.K,[]);
    interference=G.opp*energy;
    for b=1:2
        eta=G.eta(b);
        ratio=(eta*energy)./(1+eta*interference);
        q=reshape(ratio,G.K,G.S,[]);
        scores(z,b)=log(reshape(min(max(q,[],2),[],1),[],1));
    end
end
assert(all(isfinite(scores(:))))
end

function result=optimize(G,b,X,scores,cap)
eta=G.eta(b);
[sorted,idx]=sort(scores,'descend');
p=1+(numel(scores)-1)*[1 .75 .5 .25 0];
a=floor(p);q=ceil(p);u=(p-a).';
db=10/log(10);
quantiles=((1-u).*sorted(a)+u.*sorted(q))*db;
% Check the two independent evaluators on a common, unoptimized vector.
probe=X(:,1);
[fp,slot,J]=value(G,eta,probe);
geom=physical(G,b,probe);
assert(max(abs(fp*db-geom.per_target))<1e-8)
fd=finite_test(G,eta,probe,slot,J);
controls=[];
starts=X(:,idx(1:3));
titles={sprintf('screen-%d',idx(1)-1),sprintf('screen-%d',idx(2)-1),...
    sprintf('screen-%d',idx(3)-1),'analytic'};
if G.gap>0
    y=(pi/(3*G.gap))*[-sum(G.first.^2,2);sum(G.second.^2,2)];
    cellxy=floor(G.gap*G.xy+.5+1e-13);
    nominal=1+cellxy*[G.gap+1;1];
    raw=physical(G,b,y,nominal);
    assigned=physical(G,b,y);
    assert(assigned.worst+1e-8>=raw.worst)
    controls=struct('analytic',raw,'assigned',assigned,'max_ramp_error',chirp_test(G,y));
else
    y=[-angle(sum(G.A,1)).';zeros(G.N,1)];
    titles{4}='stationary';
end
starts(:,4)=y;
% A collision gives an SINR below one for at least one target sharing
% that position. Generate additional, distinct schedules when a nominal
% design collides. These schedules are used only in the warm-up solve.
rescue={};
if G.S>=G.K && G.gap>0 && controls.assigned.offset_count<G.K
    [~,~,~,ratio]=value(G,eta,y);
    cost=-log(max(realmin,ratio));
    distance=(G.off(:,1).'-G.gap*G.xy(:,1)).^2+(G.off(:,2).'-G.gap*G.xy(:,2)).^2;
    candidates=[matching(cost) matching(distance)];
    if isequal(candidates(:,1),candidates(:,2)),candidates=candidates(:,1);end
    names={'matched_sinr','matched_direction'};
    for j=1:size(candidates,2)
        fixed=candidates(:,j);
        [warm,step]=search(G,eta,y,min(cap,230),8,fixed);
        step.schedule=fixed-1;
        step.start=names{j};
        rescue{j}=step;
        titles{4+j}=names{j};
        starts(:,4+j)=warm;
    end
end
best=-inf;
trials=cell(size(starts,2),1);
for i=1:size(starts,2)
    [x,entry,cert,progress]=search(G,eta,starts(:,i),cap,8);
    if i<4,assert(abs(entry.before-sorted(i)*db)<1e-7),end
    entry.start=titles{i};
    entry.terminal=physical(G,b,x);
    assert(abs(entry.terminal.worst-entry.after)<1e-7)
    trials{i}=entry;
    if entry.after>best
        chosen=i;solution=x;history=progress;certificate=cert;best=entry.after;
    end
end
extra=[];
if ~certificate.passed && cap>=200
    % The candidate has already won by physical SINR. Keep the first
    % stop in trials, then allow this state a longer local correction.
    % Nothing is replaced on the basis of the residual alone.
    [point,extra,refined,tail]=search(G,eta,solution,min(5000,4*cap),16);
    assert(extra.after>=best-1e-8)
    tail(:,1)=tail(:,1)+history(end,1);
    history=[history(1:end-1,:);tail];
    solution=point;certificate=refined;best=extra.after;
end
evidence=physical(G,b,solution);
assert(abs(best-evidence.worst)<1e-7 && best+1e-7>=quantiles(end))
if G.gap>0,assert(best+1e-7>=controls.assigned.worst),end
assert(isequal(evidence.schedule,certificate.schedule))
[f,ids,J]=value(G,eta,solution);
fd_final=finite_test(G,eta,solution,ids,J);
w=certificate.multipliers;
assert(abs(norm(J*w)-certificate.gradient)<1e-9)
assert(abs(w.'*(f-min(f))-certificate.slack)<1e-9)
other=physical(G,3-b,solution,ids);
v=exp(1i*solution);
result=struct('level',eta,'initial_db',quantiles,'first_db',db*min(fp),...
    'initial_ids',idx(1:3)-1,'controls',controls,'trials',{trials},...
    'count',numel(scores),'warmups',{rescue},...
    'selected',titles{chosen},'trace',history,'certificate',certificate,'refinement',extra,...
    'phi',[real(v(1:G.M)) imag(v(1:G.M))],...
    'theta',[real(v(G.M+1:end)) imag(v(G.M+1:end))],...
    'solution',evidence,'other',other.worst,'derivative_error',[fd fd_final]);
end


function worst=finite_test(G,eta,x,take,J)
% A frozen schedule avoids branch switches at an equal maximum.
worst=0;
d=(1:numel(x)).';
for probe=1:3
    direction=sin((.49+probe)*d)+cos(d.^2*(probe+.031));
    direction=direction/norm(direction);
    h=2e-5;
    hi=value(G,eta,x+h*direction,take);
    lo=value(G,eta,x-h*direction,take);
    slope=J.'*direction;
    err=abs((hi-lo)/(2*h)-slope)./max(1,abs(slope));
    worst=max(worst,max(err));
end
assert(worst<2e-5)
end


function err=chirp_test(G,y)
err=0;
v=exp(1i*y);p=v(1:G.M);t=v(G.M+1:end);
for s=1:G.S
    % The two quadratic phases cancel the local r^2 and c^2 terms.
    u=G.off(s,:);
    phase=(-pi/(3*G.gap))*(2*G.second*u.'+u*u.');
    err=max(err,max(abs(p(G.D(:,s)).*t-exp(1i*phase))));
end
assert(err<1e-11)
end

function q=physical(G,b,x,fixed)
% Full aperture evaluation by explicit multiplication at each offset.
v=exp(1i*x);p=v(1:G.M);t=v(G.M+1:end);
assert(max(abs(abs(v)-1))<1e-12)
W=repmat(p,1,G.S);
for s=1:G.S,W(G.D(:,s),s)=p(G.D(:,s)).*t;end
F=G.A*W;
E=G.eta(b)*abs(F).^4;
I=G.opp*E;
C=E./(1+I);
[best,take]=max(C,[],2);
if nargin>3,take=fixed;end
index=G.ix+G.K*(take-1);
raw=E(index);inter=I(index);
db=10*log10(C(index));
legal=1/(ceil(G.K/G.S)-1+1/(G.eta(b)*G.M^4));
assert(all(isfinite(db)) && all(best>=C(index)) && min(C(index))<=legal*(1+1e-10))
q=struct('schedule',take-1,'offset',G.off(take,:),'offset_count',numel(unique(take)),...
         'echo',raw,'snr',10*log10(raw),'interference',inter,'per_target',db,'worst',min(db),...
         'upper_db',10*log10(legal));
end


function [f,take,J,ratio]=value(G,eta,x,take)
v=exp(1i*x);
phi=v(1:G.M);theta=v(G.M+1:end);
patch=reshape(phi(G.D),G.N,G.S).*(theta-1);
F=G.A*phi+G.ramp.*(G.unit*patch);
P=abs(F).^2;
E=eta*P.^2;
den=1+G.opp*E;
ratio=E./den;
if nargin==3,[~,take]=max(ratio,[],2);end
at=G.ix+G.K*(take-1);
f=log(max(realmin,ratio(at)));
if nargout<3,return,end
% Column k of perElement differentiates the log ratio in slot take(k).
% Each overlap term has identical first-layer and second-layer derivatives.
W=repmat(phi,1,G.K);
where=G.D(:,take)+G.M*(0:G.K-1);
W(where)=reshape(W(where),G.N,G.K).*theta;
weight=G.I./max(realmin,P(at).')-eta*G.opp.*P(:,take)./den(at).';
perElement=-4*imag(W.*(G.A.'*(weight.*conj(F(:,take)))));
J=[perElement;reshape(perElement(where),G.N,G.K)];
end

function [x,trial,certificate,trace]=search(G,eta,x,cap,history,varargin)
% Solve one maximin tangent problem at a time. The inverse metric uses
% limited-memory updates to the Lagrangian gradient at common weights.
[f,take,J]=value(G,eta,x,varargin{:});
db=10/log(10);
start=db*min(f);
initial=G.M/(4*G.K);
scaling=initial;
S=zeros(length(x),history);
Y=S;C=zeros(history,1);m=0;
[~,target]=min(f);
w=zeros(G.K,1);w(target)=1;
calls=1;changes=0;resets=0;limit=0;corrections=0;
maxgap=0;
trace=zeros(floor(cap/25)+2,4);
ntrace=0;
for iteration=0:cap
    low=min(f);
    offset=f-low;
    accepted=false;
    stop='';
    for retry=0:1
        if retry==1
            m=0;resets=resets+1;scaling=initial;
        end
        P=apply_metric(J,S,Y,C,m,scaling);
        [w,dualgap]=simplex_minimum(J.'*P,offset,w);
        maxgap=max(maxgap,dualgap);
        crit=norm(J*w);
        slack=offset.'*w;
        if crit<1e-5 && slack<1e-6
            stop='tolerance';break
        end
        if iteration==cap
            stop='budget';break
        end
        direction=P*w;
        gain=min(offset+J.'*direction);
        if gain<=0
            if retry==1,stop='no_ascent';end
            continue
        end
        t=min(1,pi/max(1e-20,max(abs(direction))));
        active=find(w>1e-5);
        fixup=numel(active)>1 && max(offset(active))<.1;
        if fixup
            D=J(:,active(2:end))-J(:,active(1));
            H=D.'*D;
            T=H+1e-9*max(1e-9,max(diag(H)))*eye(numel(active)-1);
        end
        for backtrack=0:24
            candidate=x+t*direction;
            test=value(G,eta,candidate,varargin{:});
            calls=calls+1;
            % Equalize active ratios when curvature spoils the tangent step.
            % A correction is retained only if the physical minimum passes.
            if fixup && backtrack<6 && min(test)<low+1e-4*t*gain
                error=test(active(1))-test(active(2:end));
                correction=D*(T\error);
                if norm(correction)<.5*t*norm(direction)
                    proposal=candidate+correction;
                    quality=value(G,eta,proposal,varargin{:});
                    calls=calls+1;
                    if min(quality)>=low+1e-4*t*gain
                        corrections=corrections+1;
                        test=quality;
                        candidate=proposal;
                    end
                end
            end
            if min(test)>=low+1e-4*t*gain
                accepted=true;break
            end
            t=t/2;
        end
        if accepted,break,end
        if retry==1,stop='line_search';end
    end
    if mod(iteration,25)==0 || ~accepted
        ntrace=ntrace+1;
        trace(ntrace,:)=[iteration db*low crit slack];
    end
    if ~accepted
        assert(~isempty(stop))
        break
    end
    [f2,take2,J2]=value(G,eta,candidate,varargin{:});
    calls=calls+1;
    assert(min(f2)>=low-1e-12)
    address=nnz(take~=take2);
    if address
        m=0;changes=changes+address;scaling=initial;
    else
        step=candidate-x;
        diff=(J-J2)*w;
        curvature=step.'*diff;
        if curvature>max(1e-22,1e-8*norm(step)*norm(diff))
            if m==history
                S(:,1:end-1)=S(:,2:end);
                Y(:,1:end-1)=Y(:,2:end);
                C(1:end-1)=C(2:end);
            else,m=m+1;end
            S(:,m)=step;
            Y(:,m)=diff;
            C(m)=1/curvature;
            scaling=min(100*initial,max(1e-5*initial,curvature/(diff.'*diff)));
        else
            limit=limit+1;
        end
    end
    x=candidate;f=f2;take=take2;J=J2;
end
trace=trace(1:ntrace,:);
assert(db*low>=start-1e-8)
assert(all(isfinite(w)) && min(w)>=0 && abs(sum(w)-1)<1e-10)
passed=crit<=1e-5 && slack<=1e-6;
certificate=struct('multipliers',w,'gradient',crit,'slack',slack,...
     'passed',passed,'schedule',take-1,'last',low,'return_reason',stop);
trial=struct('before',start,'after',db*low,'steps',iteration,'calls',calls,...
    'stop',stop,'gradient',crit,'slack',slack,'passed',passed,'changed',changes,...
    'resets',resets,'corrections',corrections,'curvature_skips',limit,'largest_QP_gap',maxgap);
end


function P=apply_metric(J,S,Y,C,m,scaling)
% Explicit two-loop recursion applied to all target columns.
P=J;
a=zeros(m,size(J,2));
for j=m:-1:1
    a(j,:)=C(j)*(S(:,j).'*P);
    P=P-Y(:,j)*a(j,:);
end
P=scaling*P;
for j=1:m
    b=C(j)*(Y(:,j).'*P);
    P=P+S(:,j)*(a(j,:)-b);
end
end

function [w,residual]=simplex_minimum(Q,h,w)
% Minimize .5*w'*Q*w+h'*w, w>=0, sum(w)=1. Keep a feasible simplex
% vector as active indices enter or leave. The reported gap uses the
% original quadratic, including when the face solve needs a tiny ridge.
n=numel(w);
if n==1,w=1;residual=0;return,end
Q=(Q+Q.')/2;
scale=max(1e-10,max(abs(Q(:))));
B=Q/scale+2e-13*eye(n);
linear=h/scale;
face=w>0;
for i=1:(5*n+20)
    ids=find(face);
    nfree=numel(ids);
    if nfree==1
        proposal=1;
    else
        kkt=[B(ids,ids) ones(nfree,1);ones(1,nfree) 0];
        solution=kkt\[-linear(ids);1];
        proposal=solution(1:nfree);
    end
    if any(proposal < -1e-13)
        current=w(ids);
        d=proposal-current;
        falling=proposal<0;
        ratios=inf(nfree,1);
        ratios(falling)=-current(falling)./d(falling);
        [t,leave]=min(ratios);
        w(ids)=max(0,current+t*d);
        w(ids(leave))=0;
        face(ids(leave))=false;
        w=w/sum(w);
        continue
    end
    w(:)=0;
    w(ids)=max(0,proposal);
    w=w/sum(w);
    derivative=B*w+linear;
    [bottom,enter]=min(derivative);
    if derivative.'*w-bottom<=1e-13 || face(enter),break,end
    face(enter)=true;
end
g=Q*w+h;
residual=max(0,w.'*g-min(g))/max(1,scale);
assert(isfinite(residual) && residual<=1e-7)
end

function take=matching(cost)
% Rectangular minimum-sum assignment. Keep a dual feasible potential
% after each augmentation. Slot 1 is a dummy source in the search.
[k,s]=size(cost);
assert(k<=s)
u=zeros(k,1);v=zeros(s+1,1);
owner=zeros(s+1,1);
for root=1:k
    owner(1)=root;
    links=zeros(s+1,1);
    slack=inf(s+1,1);
    marked=false(s+1,1);
    j=1;
    while owner(j)~=0
        marked(j)=true;
        i=owner(j);
        free=find(~marked);
        offer=cost(i,free-1).'-u(i)-v(free);
        better=offer<slack(free);
        links(free(better))=j;
        slack(free(better))=offer(better);
        [delta,entry]=min(slack(free));
        u(owner(marked))=u(owner(marked))+delta;
        v(marked)=v(marked)-delta;
        slack(free)=slack(free)-delta;
        j=free(entry);
    end
    while j>1
        owner(j)=owner(links(j));
        j=links(j);
    end
end
slots=find(owner(2:end)>0);
take=zeros(k,1);take(owner(slots+1))=slots;
selected=sum(cost((1:k).'+k*(take-1)));
assert(numel(unique(take))==k && all(take>=1))
assert(min(cost-u-v(2:end).',[],'all')>-1e-8)
assert(abs(selected-sum(u)-sum(v(2:end)))<1e-8)
end
