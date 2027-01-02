function out=check_solid(first,stop,deep)
%CHECK_SOLID Validate original and redesigned beams by direct angular summation.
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
last=-1; block=-1; count=0; peak=zeros(1,8); least=0;
result=zeros(stop-first,4);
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
        block=low;
    end
    source=one(states,seed);item=one(traces,1+j-low);
    assert(source.id==id && item.id==id && source.seed==seed && item.seed==seed)
    [scene,W,w]=build(id,samples(seed,:),source.solution,item.design);
    old=metrics(scene,W);
    new=metrics(scene,w);
    x=compare(old,item.before);y=compare(new,item.after);
    margin=(new(3:end)-old(3:end))./max(1,old(3:end));
    least=min(least,min(margin));
    assert(min(margin)>=-1.01e-8)
    t=zeros(1,4);
    if deep || seed==1
        count=count+1;
        g=integrate(scene,W,w,A,Z,C);
        t=abs(g-[item.start.error,item.result.error,item.start.scale,item.result.scale]);
        t(3:4)=t(3:4)./max(1,abs(g(3:4)));
        result(1+j-first,:)=g;
    else
        result(1+j-first,:)=nan;
    end
    peak=max(peak,[x y t]);
end
assert(max(peak)<1.e-7)
out=struct('first',first,'stop',stop,'designs',2*(stop-first),'integrated',2*count,...
    'errors',peak,'weakest',least);
if deep,out.moments=result;end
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


function p=values(x,W,w,U)
F=panel(x.r(1:3),2,[0;0;0],U);
if x.enabled,F=F+x.G*panel(x.r(4:6),6,[10;0;0],U);end
p=[sum(abs(W'*F).^2,1);sum(abs(w'*F).^2,1)];
end


function g=integrate(x,W,w,Z,q,C)
n=2048;
a=-pi+((1:n)-.5)*2*pi/n;
numerator=values(x,W,w,C.points(1:3,:))*C.points(4,:)';
den=zeros(2,1);
for j=1:4:length(Z)
    z=Z(j:j+3);
    r=sqrt(1-z.^2);
    U=[kron(r',cos(a));kron(r',sin(a));repelem(z',n)];
    v=values(x,W,w,U);
    den=den+v.^2*kron(q(j:j+3)',ones(n,1))*(2*pi/n);
end
scale=numerator./den;
g=[1-(numerator.*scale/C.area)' scale'];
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
