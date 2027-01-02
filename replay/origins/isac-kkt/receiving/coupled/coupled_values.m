function [report,scores,names]=coupled_values(input,output,first,stop)
%COUPLED_VALUES Independently propagate the stored controls and physical rays.
%   INPUT contains controls, proposed Euler triples and high precision signs.
%   No score, gradient, estimate or acceptance decision is used in the fields.
%   With no FIRST or STOP, use the complete inclusive/exclusive index set.
if nargin<3,first=0;end
if nargin<4,stop=4790;end
assert((isempty(output) || ~isfile(output)) && first>=0 && first<stop && stop<=4790)
root=fileparts(mfilename('fullpath'));
physical=fullfile(root,'..','..','..','isac');
oldpath=path;
reset=onCleanup(@()path(oldpath));
addpath(fullfile(root,'..','corners','independent'))
model=jsondecode(fileread(fullfile(physical,'run.json')));
assert(isequal(size(model.settings),[450 9]))
if isstruct(input)
    s=input;
    list=s.data;
else
    v=dir(fullfile(input,'states-*.mat'));
    list=[];
    for j=1:numel(v)
        z=load(fullfile(input,v(j).name),'data');
        list=[list;z.data]; %#ok<AGROW>
    end
    s=load(fullfile(input,'angles.mat'),'trial','marks');
    assert(all(list(1:4790,1)==(0:4789)') && all(list(1:4790,2)==0))
end
loc=find(list(:,2)==0);
assert(numel(unique(list(loc,1)))==numel(loc))
origin=zeros(4790,1);
origin(1+list(loc,1))=loc;
assert(all(origin(1+list(:,1))>0))
assert(size(s.trial,1)==4790 && size(s.trial,2)==7 && size(s.marks,2)==4)
names={'index','kind','id','seed','rate','nmse','utility','overlap','square',...
    'power_error','modulus','box','w_residual','phase_residual','rotation',...
    'ordinary','branch','slack','side','dual','micro','tick','valid',...
    'length','min_cos','margin','stable','clear','raw_flips','raw_stable'};
scores=zeros(size(list,1)+4790,numel(names));
samples=cell(8,6);
done=0;
for k=1:size(list,1)
    i=list(k,1);
    kind=list(k,2);
    if i<first || i>=stop, continue; end
    cfg=model.settings(1+list(k,3),:);
    m=cfg(1)*cfg(2);
    h=cfg(3);
    if isempty(samples{m,h})
        samples{m,h}=readmatrix(fullfile(physical,'draws',sprintf('m%dk%d.csv',m,h)));
    end
    raw=samples{m,h}(list(k,4),:);
    assert(raw(1)==list(k,4))
    x=physical_scene(cfg(:),raw(2+2*m*h:end)');
    q=unpack(list(k,:),m,h);
    y=unpack(list(origin(i+1),:),m,h);
    assert(isequal(list(k,3:4),list(origin(i+1),3:4)))
    mark=s.marks(s.marks(:,1)==i,2:4);
    base=signs(x,y.r,mark);
    z=measure(x,q,y,base,mark,kind);
    done=done+1;
    scores(done,:)=[list(k,1:4),z];
    if kind==0 && s.trial(i+1,1)==1
        q.r=s.trial(i+1,2:7)';
        z=measure(x,q,y,base,[],1);
        done=done+1;
        scores(done,:)=[i,1,list(k,3:4),z];
    end
end
scores=scores(1:done,:);
assert(all(isfinite(scores(:))) && sum(scores(:,2)==0)==nnz(origin(first+1:stop)))
if ~isempty(output),save(output,'scores','names','-v7');end
report=struct('states',done,'first',first,'stop',stop,'version',version('-release'));
end


function q=unpack(row,m,k)
n=m*(m+k);
u=row(5:end);
q.w=reshape(complex(u(1:n),u(n+1:2*n)),[m+k,m]).';
q.t=complex(u(2*n+(1:36)),u(2*n+36+(1:36))).';
q.r=u(2*n+72+(1:6)).';
end


function x=physical_scene(v,s)
assert(v(9)==0 && any(v(4)==[0 2]))
x.b=v(4);
x.k=v(3);
x.P=10^((v(5)-30)/10);
x.rho=v(6);
x.lim=repelem(max(v(7:8),0),3)*(pi/180);
x.on=v(8)>=0;
x.target=zeros(66,1);
x.target([41 58])=1;
x.cross=(s(end-3:end-2)+1i*s(end-1:end))/20;
packed=reshape(s(1:end-12),8,[]);
bridges=reshape(s(end-11:end-4),4,2);
[E,A]=ndgrid(-45:18:45,-180:36:180);
for j=1:1+x.on
    taps=packed(:,(j-1)*x.k+(1:x.k));
    paths=reshape(taps(1:4,:),2,[]);
    angles=[(paths-.5).*[2*pi;2*pi/3],[A(:),E(:)]'*(pi/180)];
    if x.on
        angles=[angles,(bridges(2*j-1:2*j,:)-.5).*[2*pi;2*pi/3]];
    end
    az=angles(1,:);
    el=angles(2,:);
    u=[cos(el).*cos(az);cos(el).*sin(az);sin(el)];
    assert(size(u,2)==2*x.k+66+2*x.on)
    dim=[6;6];
    if j==1,dim=v(1:2);end
    [a,b]=ndgrid((1:dim(1))-(dim(1)+1)/2,(1:dim(2))-(dim(2)+1)/2);
    pos=[a(:),b(:),zeros(numel(a),1)];
    offset=200*(j-1)*u(1,:);
    gains=(taps(5:6,:)+1i*taps(7:8,:))/(20*10^(j-1));
    x.array{j}=struct('u',u,'pos',pos,'offset',offset,'gains',gains);
end
end


function [R,D]=matrix(r)
c=cos(r);s=sin(r);
X=[1 0 0;0 c(1) -s(1);0 s(1) c(1)];
Y=[c(2) 0 s(2);0 1 0;-s(2) 0 c(2)];
Z=[c(3) -s(3) 0;s(3) c(3) 0;0 0 1];
R=X*Y*Z;
if nargout>1
    D=zeros(3,3,3);
    axes=[[1;0;0],X(:,2),R(:,3)];
    for h=1:3
        D(:,:,h)=cross(repmat(axes(:,h),1,3),R,1);
    end
end
end


function base=signs(x,r,mark)
sig=[];
for j=1:numel(x.array)
    R=matrix(r(3*j-2:3*j));
    c=R(:,3)'*x.array{j}.u;
    t=mark(mark(:,1)==j,:);
    if ~isempty(t)
        assert(all(abs(c(t(:,2))-t(:,3)')<4e-15))
        c(t(:,2))=t(:,3)';
    end
    sig=[sig,c>0]; %#ok<AGROW>
end
base=2*double(sig)-1;
end

function H=compress(W,g)
k=size(g,2);
H=[W(:,1:2:2*k).*g(1,:)+W(:,2:2:2*k).*g(2,:),W(:,2*k+1:end)];
end


function [A,T,raw,J,edges]=panel(z,r,b,idx,mark,deriv)
if deriv
    [R,D]=matrix(r);
else
    R=matrix(r);
end
raw=R(:,3)'*z.u;
T=raw;
if ~isempty(mark)
    row=mark(mark(:,1)==idx,:);
    if ~isempty(row)
        assert(all(abs(raw(row(:,2))-row(:,3)')<4e-15))
        T(row(:,2))=row(:,3)';
    end
end
phase=sqrt(2*(1+b))*exp(1i*pi*(z.pos*R'*z.u+z.offset));
if b
    W=phase.*max(raw,0);
else
    W=phase.*(T>0);
end
A=compress(W,z.gains);
J=[];edges=[];
if ~deriv,return;end
J=zeros(size(A,1),size(A,2),3);
d=zeros(numel(T),3);
for j=1:3
    dc=D(:,3,j)'*z.u;
    d(:,j)=dc';
    dW=1i*pi*W.*(z.pos*D(:,:,j)'*z.u);
    if b
        dW=dW+phase.*(T>0).*dc;
    end
    J(:,:,j)=compress(dW,z.gains);
end
active=find(abs(T)<=2e-6);
edges=[idx*ones(numel(active),1),T(active)',d(active,:)];
end


function z=field(x,q,mark,deriv)
[A,T,tmp,B,edges]=panel(x.array{1},q.r(1:3),x.b,1,mark,deriv);
m=x.k+66;
F=A(:,1:m);
if x.on
    [D,S,other,U,tip]=panel(x.array{2},q.r(4:6),x.b,2,mark,deriv);
    T=[T S];tmp=[tmp other];edges=[edges;tip];
    send=A(:,m+1:end).*x.cross.';
    receive=D(:,m+1:end);
    link=send*receive';
    reply=q.t.*D(:,1:m);
    F=F+link*reply;
end
Y=F'*q.w;
W=abs(Y).^2;
p=sum(W(x.k+1:end,:),2);
z.overlap=x.target'*p;
z.square=p'*p;
z.valid=(z.overlap>1e-14 && z.square>1e-20);
inv=0;
if z.square>1e-20,inv=z.overlap/z.square;end
res=x.target-inv*p;
z.nmse=(res'*res)/2;
idx=1:size(W,1)+1:(x.k-1)*(size(W,1)+1)+1;
sig=W(idx)';
W(idx)=0;
interf=.001+sum(W(1:x.k,:),2);
z.rate=sum(log1p(sig./interf))/log(2);
z.utility=z.rate-x.rho*z.nmse;
z.rays=T;
z.native=tmp;
z.stable=x.b>0 || min(abs(T))>1e-9;
if ~deriv,return;end
z.edges=edges;
weights=1./((interf+sig)*log(2));
d=repmat([-weights.*sig./interf;x.rho*inv*res],1,size(Y,2));
d(idx)=weights;
P=2*d.*Y;
dW=F*P*sqrt(x.P);
W0=q.w/norm(q.w,'fro');
z.w=norm(dW-W0*max(0,real(W0(:)'*dW(:))),'fro');
z.phi=0;
if x.on
    theta=imag(sum(conj(reply*P).*(link'*q.w),2));
    z.phi=norm(theta)/6;
end
z.g=zeros(6,1);
for j=1:3
    step=B(:,1:m,j);
    if x.on
        step=step+(B(:,m+1:end,j).*x.cross.')*(receive'*reply);
        tor=send*(U(:,m+1:end,j)'*reply)+link*(q.t.*U(:,1:m,j));
        z.g(3+j)=real(P(:)'*reshape(tor'*q.w,[],1));
    end
    z.g(j)=real(P(:)'*reshape(step'*q.w,[],1));
end
end


function [res,slack,dual]=cone(x,q,z)
r=q.r;
res=0;slack=0;dual=0;
for j=1:1+x.on
    block=3*j-2:3*j;
    if x.lim(block(1))==0,continue;end
    edge=z.edges(z.edges(:,1)==j,:);
    N=(1-2*(edge(:,2)>0)).*edge(:,3:5);
    w=r(block);
    faces=find(abs(w)>=x.lim(block));
    unit=eye(3);
    N=[N;unit(faces,:).*sign(w(faces))];
    out=face_projection(N',z.g(block),[abs(edge(:,2));zeros(numel(faces),1)]);
    res=hypot(res,out.norm);
    slack=slack+out.charge;
    dual=max(dual,out.dualError);
end
end


function item=measure(x,q,y,base,mark,kind)
if kind~=0,mark=[];end
z=field(x,q,mark,true);
[branch,slack,dual]=cone(x,q,z);
free=z.g;
free((q.r>=x.lim & free>0) | (q.r<=-x.lim & free<0))=0;
ordinary=max([z.w,z.phi,norm(free)]);
side=max([z.w,z.phi,branch,slack]);
box=max([0;abs(q.r)-x.lim]);
power=abs(norm(q.w,'fro')^2-x.P);
modulus=max(abs(abs(q.t)-1));
travel=norm([norm(q.w-y.w,'fro')/sqrt(x.P),6*norm(angle(q.t.*conj(y.t))),norm(q.r-y.r)]);
margin=min(base.*z.rays)-(x.b==0)*1e-9;
peak=[0 0];valid=0;
if kind~=1
    distances=[2e-7,pi/18000];
    for k=1:2
        for j=find(x.lim>0)'
            for sign=[1 -1]
                b=q;
                b.r(j)=min(x.lim(j),max(-x.lim(j),b.r(j)+sign*distances(k)));
                if b.r(j)==q.r(j),continue;end
                a=field(x,b,[],false);
                if a.valid && a.stable
                    valid=valid+1;
                    peak(k)=max(peak(k),a.utility-z.utility);
                end
            end
        end
    end
end
raw=sum((z.native>0)~=(z.rays>0));
rawStable=x.b>0 || min(abs(z.native))>1e-9;
clearFlag=kind~=1 && side<=1e-5 && max(peak)<=1e-6 && z.valid && z.stable;
item=[z.rate,z.nmse,z.utility,z.overlap,z.square,power,modulus,box,z.w,z.phi,...
      norm(free),ordinary,branch,slack,side,dual,peak,valid,travel,min(abs(z.rays)),...
      margin,double(z.stable),double(clearFlag),raw,double(rawStable)];
end
