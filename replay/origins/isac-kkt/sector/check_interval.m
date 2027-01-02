function out=check_interval(first,stop,deep)
%CHECK_INTERVAL Check feasible beams, angular moments and both support bounds.
% Indices are zero-based, STOP is exclusive. Defaults cover all mechanical
% and link constraints and repeat the quadrature on the first draw per mode.
if nargin<1,first=0;end
if nargin<2,stop=600;end
if nargin<3,deep=false;end
folder=fileparts(mfilename('fullpath'));
root=fullfile(fileparts(fileparts(folder)),'isac');
samples=readmatrix(fullfile(root,'draws','m4k2.csv'),'Delimiter',',');
assert(isequal(samples(:,1),(1:100)'))
assert(0<=first && first<stop && stop<=600)
last=-1; block=-1; count=0; peak=zeros(1,9); least=inf;
result=zeros(stop-first,7);
[A,Z]=gauss(512,-sqrt(.5),sqrt(.5));
C=target_integral();
for j=first:stop-1
    id=42+floor(j/100);seed=1+mod(j,100);
    if id~=last
        states=jsondecode(fileread(fullfile(folder,'reference',sprintf('mode-%d.json',id))));
        last=id;
    end
    low=j-mod(j,10);
    if block~=low
        traces=jsondecode(fileread(fullfile(folder,'results',sprintf('rec-%03d.json',low))));
        proofs=jsondecode(fileread(fullfile(folder,'certificates',sprintf('interval-%03d.json',low))));
        block=low;
    end
    source=one(states,seed);item=one(traces,1+j-low);
    assert(source.id==id && item.id==id && source.seed==seed && item.seed==seed)
    proof=one(proofs,1+j-low);
    assert(proof.id==id && proof.seed==seed)
    [scene,W,w]=build(id,samples(seed,:),source.solution,proof.beam);
    old=metrics(scene,W);
    new=metrics(scene,w);
    x=compare(old,item.before);y=compare(new,proof.actual);
    margin=(new(3:end)-old(3:end))./max(1,old(3:end));
    least=min(least,min(margin));
    assert(min(margin)>=-1.e-10 && proof.margin>=0)
    if any(strcmp(proof.action,{'reference','kept_reference'}))
        assert(isequal(W,w))
    else
        assert(any(strcmp(proof.action,{'already_safe','corrected','scaled_correction','dual_recovery','direct_beam'})))
    end
    H=item.moments.gram;b=item.moments.focus(:);c=item.moments.total(:);
    t=zeros(1,3);
    if deep || seed==1
        count=count+1;
        [M,B,T]=integrate(scene,A,Z,C);
        t=[norm(M-H,'fro')/max(1,norm(H,'fro')),norm(B-b)/max(1,norm(b)),norm(T-c)/max(1,norm(c))];
        H=M;b=B;c=T;
    end
    q=coords(w*w');
    energy=q'*H*q; cross=b'*q;
    assert(energy>0)
    loss=1-max(0,cross)^2/(C.area*energy);
    L=policies(scene,item.before);
    [~,strong]=bound(proof.proxy,proof.weights,H,b,c,C.area,L);
    weak=-inf;
    for k=1:numel(item.trials)
        a=one(item.trials,k);
        u=bound(a.proxy,a.multipliers,H,b,c,C.area,L);
        weak=max(weak,u);
    end
    lo=max(weak,strong);
    gap=loss-lo;
    assert(abs(gap-proof.strict_gap)<1.e-5 && gap>=-1.e-5)
    assert(loss<=item.start.error+1.e-9)
    delta=max(abs([weak-item.lower,strong-proof.lower,lo-proof.combined]));
    peak=max(peak,[x y t abs(loss-proof.upper) delta]);
    result(1+j-first,:)=[id,seed,loss,lo,gap,min(margin),delta];
end
assert(max(peak(1:8))<1.e-8 && peak(9)<1.e-5)
out=struct('first',first,'stop',stop,'designs',stop-first,'integrated',count,...
    'errors',peak,'weakest',least,'gap',max(result(:,5)));
if deep,out.rows=result;end
end

function L=policies(scene,record)
traceRow=[ones(1,4) zeros(1,12)];
L=zeros(0,48);
user=port(scene.users);
for j=1:2
    g=record.sinr(j);
    if g>0
        r=-g/(1+g)*repmat(user(j,:)+.001*traceRow,1,3);
        jx=16*(j-1)+(1:16);
        r(jx)=r(jx)+user(j,:);
        L(end+1,:)=r; %#ok<AGROW>
    end
end
spots=port(scene.F(:,scene.mark));
for j=1:2
    p=record.marks(j);
    if p>0
        L(end+1,:)=repmat(spots(j,:)-p*traceRow,1,3); %#ok<AGROW>
    end
end
z=vecnorm(L,2,2);
assert(~isempty(z) && min(z)>0)
L=L./z;
end

function [weak,strong]=bound(proxy,weights,H,b,c,A,L)
v=proxy(:);
y=weights(:);
assert(numel(y)==size(L,1) && numel(v)==16 && min(y)>=0)
g=2*(H*v-b)/A;
a=repmat(g,3,1)-L'*y;
allow=2.e-12*(1+norm(g)+norm(y));
D=matrix(c);
U=chol(D);
omega=2*pi*sqrt(2);
cap=sqrt(omega*A)/min(eig(D));
floorTrace=sqrt(A/max(eig(H)));
lam=inf;mu=inf;size2=0;
for j=1:3
    Y=matrix(a(16*(j-1)+(1:16)))-allow*eye(4);
    lam=min(lam,min(eig(Y)));
    Q=U'\Y/U;
    mu=min(mu,min(eig((Q+Q')/2)));
    size2=size2+norm(Q,'fro')^2;
end
mu=mu-2.e-12*(1+sqrt(size2));
d=max(0,v'*H*v/A);
k=cap*max(0,-lam);
weak=1-d-k;
if weak<0,weak=1-(.5*(k+hypot(k,2*sqrt(d))))^2;end
cost=min(max(-lam*floorTrace,-lam*cap),max(0,-mu)*sqrt(omega*A));
strong=1-max(0,sqrt(d)+.5*cost)^2;
end

function v=coords(S)
p=S(sub2ind([4,4],[1 1 1 2 2 3],[2 3 4 3 4 4]));
v=[real(diag(S));sqrt(2)*real(p(:));sqrt(2)*imag(p(:))];
end

function S=matrix(v)
S=zeros(4);
S(sub2ind([4,4],[1 1 1 2 2 3],[2 3 4 3 4 4]))=complex(v(5:10),v(11:16))/sqrt(2);
S=S+S'+diag(v(1:4));
end

function h=port(F)
z=sqrt(2)*F([1 1 1 2 2 3],:).*conj(F([2 3 4 3 4 4],:));
h=[abs(F).^2;real(z);imag(z)].';
end

function h=features(x,U)
F=panel(x.r(1:3),2,[0;0;0],U);
if x.enabled,F=F+x.G*panel(x.r(4:6),6,[10;0;0],U);end
h=port(F);
end

function [H,b,c]=integrate(x,Z,q,C)
n=2048;
a=-pi+((1:n)-.5)*2*pi/n;
b=features(x,C.points(1:3,:))'*C.points(4,:)';
H=zeros(16,16);
c=zeros(16,1);
for j=1:4:length(Z)
    z=Z(j:j+3);
    r=sqrt(1-z.^2);
    U=[kron(r',cos(a));kron(r',sin(a));repelem(z',n)];
    h=features(x,U);
    w=kron(q(j:j+3)',ones(n,1))*(2*pi/n);
    c=c+h'*w;
    k=h.*sqrt(w);
    H=H+k'*k;
end
end

function t=compare(a,b)
u=[b.rate,b.nmse,b.sinr(:)',b.marks(:)'];
t=[max(abs(a(1:2)-u(1:2))), max(abs(a(3:6)-u(3:6))./max(1,abs(u(3:6))))];
end


function [scene,W,w]=build(id,row,data,proposal)
W=reshape(complex(data.w(1,:),data.w(2,:)),6,4).';
w=reshape(complex(proposal(1,:),proposal(2,:)),6,4).';
theta=complex(data.phase(1,:),data.phase(2,:)).';
r=data.angles(:);
assert(abs(norm(W,'fro')^2-1)<1e-9 && abs(norm(w,'fro')^2-1)<1e-9)
assert(max(abs(abs(theta)-1))<1e-9)
limits=pi/2*[id<=44;ismember(id,[42,45])];
assert(all(abs(r)<=repelem(limits,3)+1e-10))
raw=reshape(row(18:49),8,4);
v=row(50:end);
coeff=(raw(5:6,:)+1i*raw(7:8,:))/2;
[az,el]=meshgrid(-180:36:180,-45:18:45);
directions=[cosd(az(:)).*cosd(el(:)) sind(az(:)).*cosd(el(:)) sind(el(:))]';
fixed=panel(r(1:3),2,[0;0;0],[rays(raw(1:4,1:2)) directions rays(v([1 2 5 6]))]);
ris=panel(r(4:6),6,[10;0;0],[rays(raw(1:4,3:4)) directions rays(v([3 4 7 8]))]);
G=zeros(4,36);
enabled=~ismember(id,[44,47]);
if enabled
    for j=1:2
        G=G+.05*complex(v(8+j),v(10+j))*fixed(:,70+j)*ris(:,70+j)';
    end
    G=G.*theta.';
end
scene=struct('r',r,'G',G,'enabled',enabled);
scene.F=fixed(:,5:70)+G*ris(:,5:70);
scene.mark=az(:)==36 & el(:)==27 | az(:)==144 & el(:)==9;
scene.users=zeros(4,2);
for j=1:2
    ix=(2*j-1):(2*j);
    scene.users(:,j)=.1*fixed(:,ix)*coeff(:,j)+.01*G*ris(:,ix)*coeff(:,j+2);
end
end


function q=metrics(x,w)
p=sum(abs(x.F'*w).^2,2);
alpha=(p'*double(x.mark))/(p'*p);
loss=norm(double(x.mark)-alpha*p)^2/2;
a=abs(x.users'*w).^2;
s=[a(1,1),a(2,2)];
a(1,1)=0;a(2,2)=0;
g=s./(.001+sum(a,2).');
q=[sum(log2(1+g)),loss,g,p(x.mark).'];
end


function [u,w]=gauss(n,a,b)
d=(1:n-1);
d=d./sqrt(4*d.^2-1);
[V,D]=eig(diag(d,1)+diag(d,-1),'vector');
u=((b-a)*D(:)+(a+b))/2;w=(b-a)*V(1,:).^2;
end


function C=target_integral()
box=[18 36 18 36;126 144 0 18];
pts=[];area=0;
for j=1:2
    ab=box(j,:);
    [t,a]=gauss(144,deg2rad(ab(1)),deg2rad(ab(2)));
    [s,b]=gauss(72,sind(ab(3)),sind(ab(4)));
    [T,Z]=ndgrid(t,s);
    U=sqrt(1-Z(:).^2);
    weights=a(:)*b;
    pts=[pts,[U.*cos(T(:)),U.*sin(T(:)),Z(:),weights(:)]']; %#ok<AGROW>
    area=area+deg2rad(ab(2)-ab(1))*(sind(ab(4))-sind(ab(3)));
end
C=struct('points',pts,'area',area);
end


function F=panel(a,n,origin,U)
c=cos(a);s=sin(a);
Q=[1 0 0;0 c(1) -s(1);0 s(1) c(1)]*[c(2) 0 s(2);0 1 0;-s(2) 0 c(2)]*...
  [c(3) -s(3) 0;s(3) c(3) 0;0 0 1];
u=Q'*U;
[t,b]=ndgrid((1:n)-(n+1)/2);
cycles=.5*(t(:)*u(1,:)+b(:)*u(2,:))+10*origin'*U;
F=sqrt(6)*exp(2i*pi*cycles).*max(u(3,:),0);
end

function v=rays(bits)
p=reshape(bits,2,[]);
a=2*pi*(p(1,:)-.5);e=2*pi/3*(p(2,:)-.5);
v=[cos(a).*cos(e);sin(a).*cos(e);sin(e)];
end

function q=one(z,i)
if iscell(z),q=z{i};else,q=z(i);end
end
