function report=audit_controls(input,output,additional)
%AUDIT_CONTROLS Rebuild the old visibility protocol from raw channel samples.
% The two bridge columns remain in the BS visibility test with RIS disabled.
% They have no physical contribution to the no-RIS link.
% The optional third argument is reserved for the sixteen supplemental
% controls constructed by check_correction. The two scopes stay separate.
if nargin<3,additional=false;end
assert(islogical(additional) && isscalar(additional) && ~isfile(output))
v=load(input,'data');
n=numel(v.data);
assert((~additional && n==209) || (additional && n==16))
audit=cell(n,1);
for j=1:n
    d=v.data{j};
    assert(d.number==j)
    sys=system_data(d);
    z=measure(sys,d.w,d.phase(:),d.angles(:),d.near,true);
    z.id=d.setting;
    z.seed=d.seed;
    z.number=j;
    z.part=d.part;
    if d.part==0
        w=d.w*sqrt(sys.watts)/norm(d.w,'fro');
        p=d.phase(:)./abs(d.phase(:));
        z.center=measure(sys,w,p,d.angles(:),d.near,false);
    end
    audit{j}=z;
end
parts=cellfun(@(z) double(z.part),audit)';
if additional
    assert(isequal(parts,repelem(7:9,[7 7 2])))
else
    assert(isequal(parts,repelem(0:6,[63 63 14 60 6 2 1])))
end
save(output,'audit','-v7')
report=struct('states',n,'rows',sum(cellfun(@(z)size(z.probes,1),audit)),...
    'ordinary',sum(cellfun(@(z)z.ordinary<=1e-5,audit)),...
    'side',sum(cellfun(@(z)z.side<=1e-5,audit)),...
    'clear',sum(cellfun(@(z)z.clear,audit)),...
    'native_flips',sum(cellfun(@(z)z.flips,audit)),...
    'max_dual_error',max(cellfun(@(z)z.dualError,audit)),...
    'max_orthogonality_error',max(cellfun(@(z)z.orthoError,audit)),...
    'version',version('-release'));
end


function s=system_data(d)
q=d.cfg(:);
assert(q(9)==0 && any(q(4)==[0 2]))
s.k=q(3);
s.m=q(1)*q(2);
s.exponent=q(4);
s.watts=10^((q(5)-30)/10);
s.weight=q(6);
s.limit=repelem(max(q(7:8),0),3)*(pi/180);
s.on=q(8)>=0;
raw=d.sample(:);
assert(numel(raw)==16*s.k+12)
taps=reshape(raw(1:end-12),8,[]);
link=reshape(raw(end-11:end-4),4,2);
s.beta=.05*(raw(end-3:end-2)+1i*raw(end-1:end));
[el,az]=ndgrid(-45:18:45,-180:36:180);
s.desired=double((az(:)>=18 & az(:)<=36 & el(:)>=18 & el(:)<=36) | ...
    (az(:)>=126 & az(:)<=144 & el(:)>=0 & el(:)<=18));
target=directions([az(:) el(:)]'*(pi/180));
for j=1:1+s.on
    group=taps(:,(j-1)*s.k+(1:s.k));
    pairs=[reshape(group(1:4,:),2,[]),link((2*j-1):(2*j),:)];
    angles=(pairs-.5).*[2*pi;2*pi/3];
    U=directions(angles);
    u=[U(:,1:end-2),target,U(:,end-1:end)];
    if j==1
        sizes=q(1:2);
        scale=.05;
    else
        sizes=[6;6];
        scale=.005;
    end
    [r,c]=ndgrid(0:sizes(1)-1,0:sizes(2)-1);
    xyz=.05*([r(:),c(:)]-(sizes(:)'-1)/2);
    M=[xyz,zeros(numel(r),1)];
    gain=scale*(group(5:6,:)+1i*group(7:8,:));
    % Contract the two paths per user. Every target and bridge stays separate.
    L=zeros(2*s.k+68,s.k+68);
    for h=1:s.k
        L(2*h-1:2*h,h)=gain(:,h);
    end
    L(2*s.k+1:end,s.k+1:end)=eye(68);
    s.panel{j}=struct('u',u,'coords',M,'offset',(j-1)*10*u(1,:),'blend',L);
end
end


function out=directions(v)
out=[cos(v(1,:)).*cos(v(2,:));sin(v(1,:)).*cos(v(2,:));sin(v(2,:))];
end


function [T,sides,F,J,edges]=aperture(data,r,b,block,near,deriv,useSigns)
% Rotate the actual sensor positions. Derivative axes are in global coordinates.
a=cos(r); h=sin(r);
X=[1 0 0;0 a(1) -h(1);0 h(1) a(1)];
Y=[a(2) 0 h(2);0 1 0;-h(2) 0 a(2)];
Z=[a(3) -h(3) 0;h(3) a(3) 0;0 0 1];
Q=X*Y*Z;
T=Q(:,3)'*data.u;
sides=T>0;
if useSigns && ~isempty(near)
    marks=near(near(:,1)==block,:);
    for t=1:size(marks,1)
        i=marks(t,2);
        assert(abs(T(i)-marks(t,3))<4e-15)
        sides(i)=marks(t,3)>0;
    end
end
L=20*pi;
phase=exp(1i*L*((data.coords*Q')*data.u+data.offset));
if b==0
    gain=sqrt(2)*(T>0);
else
    gain=sqrt(6)*max(T,0);
end
wave=phase.*gain;
F=wave*data.blend;
J=[];
edges=[];
if ~deriv,return;end
axes=[[1;0;0],X(:,2),Q(:,3)];
dc=zeros(numel(T),3);
J=zeros(size(F,1),size(F,2),3);
for k=1:3
    axis=axes(:,k);
    dQ=cross(repmat(axis,1,3),Q,1);
    slope=dQ(:,3)'*data.u;
    dc(:,k)=slope';
    gainprime=sqrt(6)*(b==2)*sides.*slope;
    dw=1i*L*wave.*((data.coords*dQ')*data.u)+phase.*gainprime;
    J(:,:,k)=dw*data.blend;
end
idx=find(abs(T)<=2e-6);
% One-based panel and direction, native cosine, selected side and its Jacobian.
edges=[repmat(block,numel(idx),1),idx(:),T(idx)',double(sides(idx))',dc(idx,:)];
end


function [z,G,H]=field(s,w,p,r,near,deriv,useSigns)
if isempty(near),near=zeros(0,3);end
[B,lb,A,dA,eb]=aperture(s.panel{1},r(1:3),s.exponent,1,near,deriv,useSigns);
z.cosines=B;
z.sides=lb;
z.edges=eb;
F=A(:,1:end-2);
if s.on
    [R,lr,D,dD,er]=aperture(s.panel{2},r(4:6),s.exponent,2,near,deriv,useSigns);
    z.cosines=[B R];
    z.sides=[lb lr];
    z.edges=[eb;er];
    P=A(:,end-1:end).*s.beta.';
    Q=D(:,end-1:end);
    link=P*Q';
    U=p.*D(:,1:end-2);
    F=F+link*U;
end
z.cosine=min(abs(z.cosines));
z.flips=sum((z.cosines>0)~=z.sides);
Y=F'*w;
power=abs(Y).^2;
idx=1:(size(Y,1)+1):((s.k-1)*(size(Y,1)+1)+1);
num=power(idx)';
power(idx)=0;
den=.001+sum(power(1:s.k,:),2);
z.rate=sum(log1p(num./den))/log(2);
t=sum(power(s.k+1:end,:),2);
z.overlap=t'*s.desired;
z.square=t'*t;
z.inv=0;
if z.square>1e-20,z.inv=z.overlap/z.square;end
err=s.desired-z.inv*t;
z.nmse=(err'*err)/(s.desired'*s.desired);
z.utility=z.rate-s.weight*z.nmse;
z.stable=s.exponent~=0 || z.cosine>1e-9;
z.physical=z.overlap>1e-14 && z.square>1e-20 && z.inv>0;
G=[];H=[];
if ~deriv,return;end
% Differentiate total utility and unnormalised desired overlap independently.
weights=zeros(size(Y,1),size(Y,2),2);
value=1./((num+den)*log(2));
V=[-value.*num./den;2*s.weight*z.inv*err/(s.desired'*s.desired)];
weights(:,:,1)=repmat(V,1,size(Y,2));
weights(idx)=value;
weights(s.k+1:end,:,2)=repmat(s.desired,1,size(Y,2));
if s.on
    counts=36;
else
    counts=0;
end
d=2*numel(w);
jac=zeros(d+counts+6,2);
dz=2*weights.*Y;
for h=1:2
    dw=F*dz(:,:,h)*sqrt(s.watts);
    jac(1:d,h)=reshape([real(dw);imag(dw)],[],1);
end
for j=1:counts
    df=1i*link(:,j)*U(j,:);
    jac(d+j,:)=differential(df,w,dz)/sqrt(counts);
end
for j=1:3
    df=dA(:,1:end-2,j);
    if s.on
        df=df+(dA(:,end-1:end,j).*s.beta.')*(Q'*U);
        dr=P*(dD(:,end-1:end,j)'*U)+link*(p.*dD(:,1:end-2,j));
        jac(end-3+j,:)=differential(dr,w,dz);
    end
    jac(end-6+j,:)=differential(df,w,dz);
end
G=jac(:,1);
H=jac(:,2);
end


function derivative=differential(df,w,dz)
u=df'*w;
derivative=[real(dot(u(:),reshape(dz(:,:,1),[],1))),real(dot(u(:),reshape(dz(:,:,2),[],1)))];
end


function z=measure(s,w,p,r,near,tests)
[h,g,t]=field(s,w,p,r,near,true,true);
assert(h.physical && h.stable && all(isfinite([g;t])))
z=rmfield(h,{'cosines','sides'});
z.angles=r;
z.limits=s.limit;
z.modulus=max(abs(abs(p)-1));
z.power_error=abs(norm(w,'fro')^2-s.watts);
z.box=max([0;abs(r)-s.limit]);
assert(z.box<1e-12 && z.modulus<1e-10 && z.power_error<1e-9)
d=2*numel(w);
v=reshape([real(w);imag(w)],[],1)/norm(w,'fro');
z.v=v;
z.q=norm(w,'fro')/sqrt(s.watts);
z.gradient=g;
z.targetGradient=t;
z.w_residual=norm(g(1:d)-max(0,v'*g(1:d))*v);
z.phase_residual=norm(g(d+1:end-6));
angular=g(end-5:end);
basic=angular;
basic((r>=s.limit & angular>0) | (r<=-s.limit & angular<0))=0;
z.rotation_residual=norm(basic);
z.ordinary=max([z.w_residual,z.phase_residual,z.rotation_residual]);
z.native_rotation=z.rotation_residual;
if h.flips>0
    [~,g0]=field(s,w,p,r,near,true,false);
    raw=g0(end-5:end);
    raw((r>=s.limit & raw>0)|(r<=-s.limit & raw<0))=0;
    z.native_rotation=norm(raw);
end
prices=zeros(0,9);
z.branch=0;
z.slack=0;
z.largestVertex=0;
z.cycle=0;
z.dualError=0;
z.orthoError=0;
for j=1:2
    block=(j-1)*3+(1:3);
    if s.limit(block(1))==0,continue;end
    a=h.edges(h.edges(:,1)==j,:);
    rays=(1-2*a(:,4)).*a(:,5:7);
    walls=find(abs(r(block))>=s.limit(block));
    H=eye(3);
    signs=sign(r(block(walls)));
    M=[rays;H(walls,:).*signs(:)];
    b=[abs(a(:,3));zeros(numel(walls),1)];
    q=face_projection(M',angular(block),b);
    labels=[a(:,2);-walls(:)];
    values=[a(:,3);signs(:)];
    prices=[prices;repmat(j,numel(labels),1),labels,values,M,q.multiplier,b,b.*q.multiplier]; %#ok<AGROW>
    z.branch=hypot(z.branch,q.norm);
    z.slack=z.slack+q.charge;
    z.largestVertex=z.largestVertex+q.maxVertex;
    z.cycle=max(z.cycle,q.cycle);
    z.dualError=max(z.dualError,q.dualError);
    z.orthoError=max(z.orthoError,q.orthoError);
end
z.prices=prices;
z.side=max([z.w_residual,z.phase_residual,z.branch,z.slack]);
if ~tests,return;end
probes=zeros(0,11);
best=zeros(1,2);
sizes=[2e-7,pi/18000];
for j=1:2
    for axis=find(s.limit>0)'
        for signum=[1,-1]
            a=r;
            a(axis)=max(-s.limit(axis),min(s.limit(axis),r(axis)+signum*sizes(j)));
            moved=a(axis)~=r(axis);
            u=field(s,w,p,a,[],false,false);
            valid=moved && u.physical && u.stable;
            gain=u.utility-z.utility;
            if valid,best(j)=max(best(j),gain);end
            probes(end+1,:)=[j,axis*signum,a(axis)-r(axis),moved,u.stable,u.physical,...
                valid,any((u.cosines>0)~=h.sides),u.cosine,u.overlap,gain]; %#ok<AGROW>
        end
    end
end
z.probes=probes;
z.micro=best(1);
z.tick=best(2);
z.clear=z.side<=1e-5 && max(best)<=1e-6;
end
