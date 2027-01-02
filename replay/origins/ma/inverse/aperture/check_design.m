function out=check_design(first,stop,root,states,replacements)
%CHECK_DESIGN Independent fixed-power ZF and aperture checks, EXTRA = 0.
% check_design(0,1) checks all eleven factors on layout zero.
% check_design() checks all 100 layouts. Offsets are zero-based, stop excluded.
% root points to the MA directory, states to the folder of layout-XX.json.
% This function reads only the geometry and the requested endpoint files.
% Give a fifth argument, the name of the replacement file, to check the
% designs obtained by continuing all exchanges to a stationary grid.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(first),first=0;end
if nargin<2 || isempty(stop),stop=100;end
if nargin<3 || isempty(root),root=fileparts(fileparts(here));end
if nargin<4 || isempty(states),states=fullfile(here,'states');end
assert(isscalar(first) && isscalar(stop) && first<stop && ...
       ismember(first,0:99) && ismember(stop,1:100),'Invalid layout interval')
fullCheck=nargin>=5 && ~isempty(replacements);
if fullCheck
    extended=jsondecode(fileread(replacements));
    assert(numel(extended)==27)
    used=false(size(extended));
end
bank=jsondecode(fileread(fullfile(root,'inputs','geometry.json')));
assert(size(bank.gain,1)>=stop && size(bank.folded,1)>=stop)
% The two physical endpoints share an outer integration rule. The predictor
% uses an independent rule. No optimizer or archived rate table is loaded.
phys=legendre01(92);
pred=legendre01(106);
test=legendre01(84);
ix=indices();
errorNames={'raw','rate','margin','proxy','prefix','choiceLoss',...
    'stableLoss','coefficient','frankWolfeGap','residualEnergy',...
    'normSquared','predictorOrder','previous','envelope','interpolation',...
    'subsetLoss','upper'};
floorNames={'boundary','distance','priorGap','gammaGap','tangentGap',...
    'cellGap','maskGap','upperGap','interpolationGap','localGap','proxyGap','refinementGain'};
errors=zeros(1,numel(errorNames));
lower=inf(1,numel(floorNames));
mismatch=0;cases=0;stable=0;
for layout=first:stop-1
    file=fullfile(states,sprintf('layout-%02d.json',layout));
    row=jsondecode(fileread(file));
    assert(row.layout==layout && row.extra==0 && numel(row.levels)==11,...
           'Expected the five-user single-Gamma study in %s',file)
    gain=reshape(bank.gain(layout+1,1:5),5,1);
    u=reshape(bank.folded(layout+1,1:5,:),5,2);
    assert(all(isfinite(gain) & gain>0) && all(isfinite(u),'all'))
    model=responses(u,ix);
    for j=1:11
        if iscell(row.levels),s=row.levels{j};else,s=row.levels(j);end
        assert(s.db==5*j-25,'Unexpected factor at layout %d index %d',layout,j-1)
        repeat=fullCheck && ~s.initial.stable;
        if repeat
            matched=0;
            for q=1:numel(extended)
                if iscell(extended),r=extended{q};else,r=extended(q);end
                if r.layout==layout && r.db==s.db
                    assert(~used(q) && r.initial.stable && r.initial.cycles>6)
                    seq0=s.initial.history(:);
                    seq=r.initial.history(:);
                    assert(max(abs(seq0-seq(1:numel(seq0))))<5e-9)
                    used(q)=true;
                    matched=matched+1;
                    s=r;
                end
            end
            assert(matched==1)
        end
        k=10^(s.db/10);
        c=6*k;
        beta=gain/(5*(1+k));
        rule=physical_rule(phys,beta,c);
        previous=spaced(model.corr,c,rule);
        [start,greedyErr]=greedy_endpoint(model,s.initial,k,beta,repeat);
        [raw,rawMargin,Ar]=physical(start,model.u,k,rule);
        [rate,margin,At]=physical(s.position,model.u,k,rule);
        [e,g,tie]=certificate(s.bound,ix,model,c,beta,previous,pred,test,...
                              Ar,At,raw,rate,[start;s.position]);
        dif=[abs(sum(raw)-s.raw),abs(sum(rate)-s.rate),...
             abs(margin(1)-s.margin),greedyErr,e];
        floorNow=[min(rawMargin(2:3),margin(2:3)),g,sum(rate)-sum(raw)];
        assert(all(isfinite([dif floorNow])) && max(dif)<1e-7 && ...
               min(floorNow)>-1e-7,...
               'Layout %d, %d dB, errors %s and margins %s',...
               layout,s.db,mat2str(dif,10),mat2str(floorNow,10))
        errors=max(errors,dif);
        lower=min(lower,floorNow);
        mismatch=mismatch+tie;
        cases=cases+1;
        stable=stable+double(s.initial.stable);
    end
end
assert(cases==11*(stop-first))
if fullCheck
    assert(stable==cases)
    if first==0 && stop==100,assert(all(used(:)));end
end
out=struct('first',first,'stop',stop,'layouts',stop-first,'cases',cases,...
    'physicalEndpoints',2*cases,'masks',32*cases,'stable',stable,...
    'alternateMinimizers',mismatch,'maxAbs',cell2struct(num2cell(errors),errorNames,2),...
    'minimum',cell2struct(num2cell(lower),floorNames,2));
end

function ix=indices()
% Python enumerates y fastest and its last mask bit represents user five.
[y,x]=ndgrid(-12:12,-18:18);
ix.add=[x(:) y(:)]/6;
[y,x]=ndgrid(-36:36,-54:54);
ix.sample=[x(:) y(:)]/18;
ix.mask=dec2bin(0:31,5)-'0';
[ix.right,ix.left]=find(tril(true(5),-1));
% Every cell is a closed 7-by-7 block on the fine lattice. Repeated
% boundary nodes are intentional. No two feasible antennas share a cell.
[y,x]=ndgrid(0:11,0:17);
[dy,dx]=ndgrid(0:6,0:6);
ix.blocks=1+6*(y(:)+73*x(:))+(dy(:)+73*dx(:)).';
assert(isequal(size(ix.blocks),[216 49]) && sqrt(2)/3<.5)
assert(isequal(unique(ix.blocks(:)),(1:size(ix.sample,1)).'))
end

function ap=responses(u,ix)
ap.u=u;
ap.xy=ix.add;
ap.grid=exp(2i*pi*(ix.add*u.'));
ap.dense=exp(2i*pi*(ix.sample*u.'));
% The Hessian of cos(2*pi*du'*x) supplies one 1-D interpolation error
% per coordinate. The maximum *fine* step is 1/18 wavelength.
du=u(ix.left,:)-u(ix.right,:);
ap.remainder=sum((2*pi*du/18).^2,2)/8;
% Correlation floors from the two strict corner triangles in B7.
a=abs(u(:,1)-u(:,1).');
b=abs(u(:,2)-u(:,2).');
near=.5*a.*b./max(hypot(a,b),realmin);
far=.5*min(a,b);
arc=@(z)cos(pi*min(1,max(0,6*a+4*b-2*z)));
ap.corr=min(1,max(0,(arc(0)+arc(near)+arc(far))/3));
ap.corr(1:6:end)=0;
end

function [p,dif]=greedy_endpoint(ap,h,k,beta,repeat)
% Rescore all six addition prefixes and the retained exchange endpoint
% using fresh factorizations. A stable flag also implies no better swap.
before=h.greedy(:)+1;
after=h.selected(:)+1;
seq=h.history(:);
assert(numel(before)==6 && numel(after)==6 && ...
       all(ismember([before;after],1:size(ap.grid,1))))
assert(numel(unique(before))==6 && numel(unique(after))==6)
if repeat,limit=64;else,limit=6;end
assert(ismember(h.cycles,1:limit) && (h.cycles==limit || h.stable) && ...
       h.inverses==numel(seq) && numel(seq)==6*(1+h.cycles))
assert(all(isfinite(seq)) && min(diff(seq(6:end)))>=-5e-9)
prefix=zeros(6,1);loss=0;
for j=1:6
    prefix(j)=proxy(ap.grid(before(1:j),:),k,beta);
    best=best_addition(ap,before(1:j-1),before(j),k,beta);
    loss=max(loss,best-prefix(j));
end
p=ap.xy(after,:);
final=proxy(ap.grid(after,:),k,beta);
stableLoss=0;
if h.stable
    for j=1:6
        other=after;
        other(j)=[];
        best=best_addition(ap,other,after(j),k,beta);
        stableLoss=max(stableLoss,best-final);
    end
end
dif=[abs(final-seq(end)),max(abs(prefix-seq(1:6))),loss,stableLoss];
end

function f=proxy(A,k,beta)
% EXTRA = 0 gives regularization d = 2, even with fewer than six rows.
R=chol(k*(A'*A)+2*eye(5));
diagY=sum(abs(R\eye(5)).^2,2);
f=sum(log2(1+beta./diagY));
end

function best=best_addition(ap,other,selected,k,beta)
ok=true(size(ap.xy,1),1);
for j=reshape(other,1,[])
    ok=ok & sum((ap.xy-ap.xy(j,:)).^2,2)>=.25-1e-12;
end
assert(ok(selected),'Infeasible greedy choice')
A=ap.grid(other,:);
R=chol(k*(A'*A)+2*eye(5));
v=ap.grid(ok,:)/R;
Yv=v/R';
diagY=sum(abs(R\eye(5)).^2,2).';
candidate=diagY-k*abs(Yv).^2./(1+k*sum(abs(v).^2,2));
assert(min(candidate,[],'all')>0)
best=max(sum(log2(1+beta.'./candidate),2));
end

function g=legendre01(n)
% Gauss-Legendre nodes and weights on [0,1] from the Jacobi matrix.
j=1:n-1;
v=j./sqrt((2*j-1).*(2*j+1));
[Q,x]=eig(diag(v,1)+diag(v,-1),'vector');
g.t=(1+x)/2;
g.w=(Q(1,:).^2).';
assert(min(g.t)>0 && max(g.t)<1 && abs(sum(g.w)-1)<1e-12)
end

function r=physical_rule(g,beta,c)
% Shared Laplace coordinates for each user's physical rate, nearest pair
% and flattened mean. The desired *scatter* always has rank d = 2.
scale=2+c;
top=log1p(46*scale*beta.');
u=g.t*top;
s=expm1(u)/scale;
r.tau=s./(1+s);
r.zero=-expm1(-2*log1p(s));
r.weights=(g.w*top).*exp(-s./beta.')./(-expm1(-u))/log(2);
end

function y=integrated(r,att,ids)
A=reshape(att,[],numel(ids));
z=r.zero(:,ids);
y=sum(r.weights(:,ids).*(z+(1-z).*(1-A)),1).';
end

function y=spaced(corr,c,r)
% Evaluate the old per-user ceiling from geometry alone. Diagonal Gram
% spectra avoid a separate integration of the flat retention density.
n=size(r.tau,1);
p=[ones(5*n,1) zeros(5*n,4)];
spec=c*[r.tau(:) ones(5*n,4)];
y=integrated(r,angular(spec,p),1:5);
nearest=max(corr,[],2);
ids=find(nearest>0);
if isempty(ids),return,end
x=c*max(0,1-sum(corr(ids,:).^2,2)/4);
t=reshape(r.tau(:,ids),[],1);
spec=[c*t repmat(reshape(repelem(x,n),[],1),1,4)];
flat=integrated(r,angular(spec,p(1:numel(t),:)),ids);
% The pair relaxation only drops constraints from the mean projection.
% Analytic two-column eigenvalues avoid loss of the small root near r=1.
a=reshape(repelem(nearest(ids),n),[],1);
gap=hypot(1-t,2*a.*sqrt(t));
hi=c*(1+t+gap)/2;
lo=c^2*t.*(1-a.^2)./hi;
wt=(1-(1-t)./gap)/2;
pair=integrated(r,angular([lo hi],[1-wt wt]),ids);
y(ids)=min([y(ids) flat pair],[],2);
end

function [values,margin,A]=physical(pos,u,k,r)
assert(isequal(size(pos),[6 2]) && all(isfinite(pos),'all'))
dist2=(pos(:,1)-pos(:,1).').^2+(pos(:,2)-pos(:,2).').^2;
dist2(1:7:end)=inf;
box=min([3 2]-abs(pos),[],'all');
sep2=min(dist2,[],'all');
margin=[min(box,sep2-.25) box sqrt(sep2)-.5];
assert(margin(1)>=-2.01e-9,'Antenna separation or mechanical window')
A=exp(2i*pi*(pos*u.'));
S=k*(A'*A);
S=(S+S')/2;
% Columns of r.tau are stacked by target user. Shrink one row and one
% column of the mean Gram at every Laplace coordinate.
n=size(r.tau,1);
G=repmat(S,1,1,5*n);
for i=1:5
    ids=(i-1)*n+(1:n);
    h=reshape(sqrt(r.tau(:,i)),1,1,n);
    G(i,:,ids)=G(i,:,ids).*h;
    G(:,i,ids)=G(:,i,ids).*h;
end
lambda=zeros(5*n,5);prob=lambda;
if exist('pageeig','builtin') || exist('pageeig','file')
    [U,D]=pageeig(G);
    for i=1:5
        ids=(i-1)*n+(1:n);
        lambda(:,i)=real(reshape(D(i,i,:),[],1));
        prob(ids,:)=reshape(abs(U(i,:,ids)).^2,5,n).';
    end
else
    for j=1:5*n
        [U,d]=eig(G(:,:,j),'vector');
        lambda(j,:)=real(d(:)).';
        prob(j,:)=abs(U(ceil(j/n),:)).^2;
    end
end
assert(min(lambda,[],'all')>=-1e-8 && max(abs(sum(prob,2)-1))<1e-8)
values=integrated(r,angular(max(0,lambda),prob),1:5);
end

function y=angular(lambda,prob)
% Invert the repeated-pole transform of the projected mean (A10).
% n = 6, m = 5 for a full null space or m = 2 for one competing column.
% This contour works with tied eigenvalues. Each coefficient below is
% built from elementary symmetric polynomials with its own root omitted.
[batch,m]=size(lambda);
d=7-m;
assert(ismember(m,[2 5]) && isequal(size(lambda),size(prob)))
coeff=zeros(batch,m);
factor=factorial(6:-1:d).'/factorial(d);
for j=1:m
    e=ones(batch,1);
    for h=[1:j-1 j+1:m]
        e=[e zeros(batch,1)]+[zeros(batch,1) e.*lambda(:,h)];
    end
    coeff(:,j)=e*factor;
end
base=min(lambda,[],2);
step=.080;
w=1+1i*(0:60)*step;
z=2.75*w.^2;
weights=(factorial(d)*2*step*2.75/pi)*w.*exp(z);
weights(1)=weights(1)/2;
den=1;T=0;B=0;R=0;
for j=1:m
    invPole=1./(z+(lambda(:,j)-base));
    den=den.*invPole;
    T=T+invPole.*coeff(:,j);
    B=B+invPole.*prob(:,j);
    R=R+invPole.^2.*(coeff(:,j).*prob(:,j));
end
y=exp(-base).*real((den.*B.^(d-1).*(T.*B+d*R))*weights.');
assert(all(isfinite(y)) && min(y)>-1e-8 && max(y)<1+1e-8,...
       'Projected mean transform outside the probability range')
end

function [f,der]=predictor(g,beta,z,tau)
% Single noncentral Gamma with shape two and scale v. Use the derivative
% as its own integral exp(-s/beta-z*s/D)/D^3, D = 1+v*s.
shape=size(z);
beta=reshape(beta,1,[]);
z=reshape(z,1,[]);
v=1+reshape(tau,1,[]);
assert(all(z>=0) && all(v>=1))
scale=3*v+z;
top=log1p(51*scale.*beta);
u=g.t*top;
s=expm1(u)./scale;
ell=log1p(v.*s);
r=-(z.*s)./(1+v.*s);
base=(g.w*top).*exp(-s./beta)/log(2);
f=reshape(sum(base.*(-expm1(r-2*ell))./(-expm1(-u)),1),shape);
der=reshape(sum(base.*exp(r-3*ell+u)./scale,1),shape);
assert(all(isfinite(f) & f>=0 & isfinite(der) & der>0,'all'))
end

function [dif,gap,tie]=certificate(h,ix,ap,c,beta,previous,g,q,Ar,At,raw,rate,xy)
% The stored center and coefficients specify an upper certificate. Rebuild
% the normalized ridge solution there, without following the FW trajectory.
a=h.center(:);
assert(isequal(size(a),[10 1]) && all(isfinite(a)) && max(abs(a))<=1+1e-10)
K=eye(5);
K(sub2ind([5 5],ix.left,ix.right))=a;
K=K+triu(K,1).';
assert(min(eig(K))>=-1e-9,'Invalid aperture Gram center')
C=h.coefficients;
assert(isequal(size(C),[5 5]) && isreal(C) && all(isfinite(C),'all') && ...
       all(diag(C)==1))
% Five constrained solves with diagonal entry fixed to one.
fit=eye(5);
for i=1:5
    keep=[1:i-1 i+1:5];
    fit(keep,i)=(c*K(keep,keep)+2*eye(4))\(-c*K(keep,i));
end
tau=sum((C-eye(5)).^2,1).';
z=c*diag(C.'*K*C);
assert(numel(h.z)==5 && numel(h.tau)==5 && min(z)>=-1e-9)
z=max(z,0);
[F,slope]=predictor(g,beta,z,tau);
[alternate,altSlope]=predictor(q,beta,z,tau);
check=max(abs([alternate-F;altSlope-slope]));
assert(isfinite(h.quad_check) && h.quad_check>=0 && h.quad_check<1e-9)
% Score the coarse linear oracle by complex residual amplitudes. The same
% representation evaluates all fine nodes, keeping the center subtracted.
dEnergy=1./(log(2)*(1./beta+2+z+2*tau));
fw=max((c*abs(ap.grid*C).^2-z.')*dEnergy);
signed=(c*abs(ap.dense*C).^2-z.').*slope.';
atNodes=signed*ix.mask.';
% Explicit incidence list of all 49 closed nodes for each of 216 cells.
% A negative sixth maximum must still be included in the average.
allCells=reshape(atNodes(ix.blocks(:),:),216,49,32);
peaks=reshape(max(allCells,[],2),216,32);
ordered=sort(peaks,1,'descend');
envelope=mean(ordered(1:6,:),1).';
% Sum the user coefficients of each cosine before taking its absolute
% value. This is the interpolation remainder of the joint tangent.
pair=2*c*(C(ix.left,:).*C(ix.right,:)).*slope.';
inflation=abs(ix.mask*pair.')*ap.remainder;
limit=ix.mask*F+(1-ix.mask)*previous+envelope+inflation;
[optimum,best]=min(limit);
id=h.subset+1;
assert(ismember(id,1:32) && all(isfinite(limit)) && all(inflation>=0))
upper=min(sum(previous),optimum+1e-8);
tie=double(best~=id);
dif=[max(abs(C-fit),[],'all'),abs(h.discrete_gap-fw),...
     max(abs(h.z(:)-z)),max(abs(h.tau(:)-tau)),check,...
     abs(h.previous-sum(previous)),abs(h.envelope-envelope(id)),...
     abs(h.interval-inflation(id)),limit(id)-optimum,abs(h.upper-upper)];
% Check each step at both actual arrays, including every mask. Empty
% mask is omitted only from the cell slack where it is identically zero.
actual=[raw rate];
b=(c/6)*[sum(abs(Ar*C).^2,1).' sum(abs(At*C).^2,1).'];
individual=predictor(g,[beta beta],b,[tau tau]);
tangent=slope.*(b-z);
slack=envelope+inflation-ix.mask*tangent;
total=sum(actual,1);
ridge=[proxy(Ar,c/6,beta) proxy(At,c/6,beta)];
local=local_cells(xy,ix,ap,c,C,z,slope,atNodes,peaks,inflation);
gap=[min(previous-actual,[],'all'),min(individual-actual,[],'all'),...
     min(F+tangent-individual,[],'all'),min(slack(2:end,:),[],'all'),...
     min(limit-total,[],'all'),min(upper-total),local,min(ridge-total)];
end

function gap=local_cells(xy,ix,ap,c,C,z,slope,atNodes,peaks,inflation)
% Pointwise independent check at all twelve retained antenna positions.
% Use the right-hand cell on an interior edge, the last on the upper edge.
% Map roundoff on the mechanical boundary back into the closed rectangle
% for *this interpolation diagnostic only*. Rates use the actual positions.
t=min(max(18*(xy+[3 2]),0),[108 72]);
corner=min(floor(t),[107 71]);
delta=t-corner;
where=1+corner(:,2)+73*corner(:,1);
cellId=1+floor(corner(:,2)/6)+12*floor(corner(:,1)/6);
assert(numel(unique(cellId(1:6)))==6 && numel(unique(cellId(7:12)))==6)
f=delta(:,1);g=delta(:,2);
left=(1-g).*atNodes(where,:)+g.*atNodes(where+1,:);
right=(1-g).*atNodes(where+73,:)+g.*atNodes(where+74,:);
interp=(1-f).*left+f.*right;
phase=exp(2i*pi*((t/18-[3 2])*ap.u.'));
value=((c*abs(phase*C).^2-z.').*slope.')*ix.mask.';
remainder=inflation.'-abs(interp-value);
local=peaks(cellId,:)+inflation.'-value;
gap=[min(remainder(:,2:end),[],'all') min(local(:,2:end),[],'all')];
end
