function report=verify_curvature(folder,inputfile)
%VERIFY_CURVATURE Independent analytic Hessian after eliminating MR powers.
% Uses base MATLAB and the geometry-only file from wave_inputs.py.
% folder contains the 72 records of angles45.py --all (including AP).
if nargin<2
    inputfile=fullfile(fileparts(fileparts(mfilename('fullpath'))),...
        'replay','origins','coop','polish','wave-inputs.json');
end
raw=jsondecode(fileread(inputfile));
d=raw.m25;
for key={'a','d','b','r','gd','gr','t'}
    name=key{1};s=d.(name);
    d.(name)=complex(s.re,s.im);
    assert(max(abs(abs(d.(name))-1),[],'all')<1e-11)
end
items=struct([]);
for index=[35:46 55:66]
    tag=sprintf('M%03d',index);
    for opt={'MR-S-TS','MR-TTS-TS'}
        method=opt{1};
        sample=jsondecode(fileread(fullfile(folder,[tag '-' method '.json'])));
        assert(strcmp(sample.method,method) && strcmp(field(sample,'case'),tag))
        s=sample.settings;
        assert(s.cells==25 && s.signed && s.single==0 && s.power==50 && s.ground_db==10)
        assert(s.leo_db==20*(index<50) && abs(s.limit-(mod(index-35,20)+1)/100)<1e-12)
        p=field(sample.paths.follow_up,'end');
        h=sample.checks.final_check;
        item=reduced(d,s,p,strcmp(method,'MR-TTS-TS'),h);
        item.name=tag;item.method=method;
        if isempty(items),items=item;else,items(end+1)=item;end %#ok<AGROW>
    end
end
assert(numel(items)==48)
report=struct('rows',numel(items),'all_negative',all([items.max_eigenvalue]<0),...
    'worst_eigenvalue',max([items.max_eigenvalue]),...
    'largest_gradient',max([items.max_gradient]),...
    'max_extreme_eigenvalue_error',max([items.extreme_error]),...
    'max_kkt_error',max([items.kkt_error]),'items',items);
end

function y=field(s,name)
if isfield(s,name),y=s.(name);else,y=s.(matlab.lang.makeValidName(name));end
end

function [a,g,H]=form(v,X,Q)
% v=base+sum(X,2), X(:,j) rotates with angle j. Q is Hermitian.
U=X'*(Q*X);
t=X'*(Q*v);
a=real(v'*Q*v);
g=2*imag(t);
H=2*real(U-diag(t));
end

function report=reduced(d,s,p,fast,m)
% All derivatives below hold the physical MR coefficients fixed until
% solving the bordered first derivative equations, not fixed watts.
K=10^(s.leo_db/10);A=10^(s.ground_db/10);
rv=.004/(1+A);
r=sqrt(A*rv)*d.r.*exp(1i*p.angles);
C=zeros(4,18);S=zeros(6,18);D=zeros(6,18);
b=zeros(6,1);gb=zeros(150,6);hb=cell(1,6);
gs=zeros(150,18);hs=cell(1,18);gd=zeros(150,6,18);hd=cell(6,18);
gc=zeros(150,4,18);hc=cell(4,18);
eye16=eye(16);gain=d.gain;
% Order the 150 angles panel by panel, as in the Python derivative.
ids=@(k)(k-1)*25+(1:25);
for k=1:6
    col=ids(k);
    X=sqrt(1000/1001*gain.gr(k))*r(k,:).*d.gr(k,:);
    v=sqrt(1000/1001*gain.gn(k))*d.gd(k)+sum(X);
    [a,g,h]=form(v,X,1);
    b(k)=a+1+(gain.gn(k)+gain.gr(k)*25*rv*(A+1001))/1001;
    gb(col,k)=g;
    hb{k}=zeros(150);
    hb{k}(col,col)=h;
end

for j=1:3
    t=d.t(j,:).';
    T=gain.ng(j)/(1+K)*(eye16+K*(t*t'));
    Q=cell(1,6);X=Q;H=Q;B=Q;base=Q;
    for k=1:6
        av=gain.nr(j,k)/(1+K);
        U=sqrt(K*av)*reshape(d.a(j,k,:),16,1)*reshape(d.b(j,k,:),1,25);
        X{k}=U.*r(k,:);
        base{k}=sqrt(K*gain.nn(j,k)/(1+K))*reshape(d.d(j,k,:),16,1);
        H{k}=base{k}+sum(X{k},2);
        B{k}=rv*(U*U');
        f=gain.nn(j,k)/(1+K)+av*25*.004;
        Q{k}=B{k}+f*eye16;
    end
    for k=1:6
        n=(j-1)*6+k;
        col=ids(k);
        [w,g,h]=form(H{k},X{k},eye16);
        watts=w+fast*real(trace(Q{k}));
        C(1+j,n)=watts/s.power;
        gc(col,1+j,n)=g/s.power;
        hc{1+j,n}=h/s.power;
        [leak,a,L]=form(H{k},X{k},T);
        C(1,n)=(leak+fast*real(trace(T*Q{k})))/s.limit;
        gc(col,1,n)=a/s.limit;
        hc{1,n}=L/s.limit;
        S(k,n)=watts^2;
        gs(col,n)=2*watts*g;
        hs{n}=2*(g*g'+watts*h);
        if fast
            % Subtract the desired term analytically from the conditional
            % fourth moment to keep the self-variance well scaled.
            av=gain.nr(j,k)/(1+K);
            f=gain.nn(j,k)/(1+K)+av*25*.004;
            f2=f^2+av^2*25*rv^2*(1+2*A);
            tr=real(trace(B{k}));
            [a,q,Z]=form(H{k},X{k},B{k});
            y=X{k}'*base{k};
            delta=real(H{k}'*(H{k}-base{k}));
            D(k,n)=norm(B{k},'fro')^2+2*a+2*f*(w+tr)+...
                34*av*rv*(tr+2*delta)+272*f2-256*f^2;
            gd(col,k,n)=2*q+2*f*g+68*av*rv*(g-imag(y));
            hd{k,n}=2*Z+2*f*h+68*av*rv*(h+diag(real(y)));
        else
            [a,q,Z]=form(H{k},X{k},Q{k});
            D(k,n)=a;gd(col,k,n)=q;hd{k,n}=Z;
        end
        for i=1:6
            if i==k,continue,end
            row=ids(i);
            % E |h_i^H h_k|^2, with the matching direction for stream k.
            [e1,q,Y]=form(H{i},X{i},H{k}*H{k}'+fast*Q{k});
            [~,v,Z]=form(H{k},X{k},H{i}*H{i}'+Q{i});
            D(i,n)=e1+real(H{k}'*Q{i}*H{k})+fast*real(trace(Q{i}*Q{k}));
            gd(row,i,n)=q;gd(col,i,n)=v;
            z=H{i}'*H{k};
            dz1=-1i*X{i}'*H{k};
            dz2=1i*H{i}'*X{k};
            crossblock=2*real(conj(dz1)*dz2+conj(z)*(X{i}'*X{k}));
            hd{i,n}=[Y,crossblock;crossblock.',Z];
        end
    end
end
% F=[S*c-gamma*(b+D*c); 1-C*c]. Keep only active streams and
% resources. Positive multipliers and the two strict inactive margins
% permit a local fixed-support calculation.
w=reshape(p.coeff.',18,1);
gamma=p.value;
W=w.*sum(C(2:4,:),1).'*s.power;
I=find(W>1e-7);
R=find(p.rho(:)>1e-7);
assert(isequal(I(:),m.streams(:)+1) && isequal(R(:),m.resources(:)+1))
assert(numel(I)+1==6+numel(R))
assert(min(w)>=0 && all(isfinite(w)))
den=b+D*w;
used=C*w;
primal=max([max(abs((S*w)./den-gamma)),max(abs(used(R)-1)),...
    max(abs((S*w)./den-p.sinr(:))),max(abs(used(2:4)*s.power-p.power(:))),...
    abs(used(1)*s.limit-p.gt)]);
inactive_resource=min([1;1-used(setdiff(1:4,R))]);
assert(primal<1e-8 && inactive_resource>1e-8)
J=[S(:,I)-gamma*D(:,I),-den;-C(R,I),zeros(numel(R),1)];
n=size(J,2); E=eye(n);
% Diagonal scaling holds only at this evaluation point.
U=diag([w(I);gamma]);
V=diag([1./den;ones(numel(R),1)]);
scaled=V*J*U;
assert(rcond(scaled)>1e-10)
lm=-V*(scaled'\(U*E(:,end)));
a=lm(1:6); mu=zeros(4,1); mu(R)=lm(7:end);
assert(min(lm)>0)
dual=(S-gamma*D)'*a-C'*mu;
rel=dual./((S+gamma*D)'*a+C'*mu);
inactive_stream=min(-rel(setdiff(1:18,I)));
assert(inactive_stream>1e-10 && max(abs(rel(I)))<1e-8)
% Derivatives with respect to angles and joint variables.
Ftheta=[-gamma*gb.';zeros(numel(R),150)];
Htt=zeros(150);
Htu=zeros(150,n);
Huu=zeros(n);
Htu(:,end)=-gb*a;
for i=1:6
    Htt=Htt-gamma*a(i)*hb{i};
end
for l=1:numel(I)
    j=I(l);
    k=1+mod(j-1,6);
    c=ids(k);
    G=-gamma*gd(:,:,j);
    G(:,k)=G(:,k)+gs(:,j);
    Ftheta=Ftheta+w(j)*[G.';-gc(:,R,j).'];
    Htu(:,l)=G*a-gc(:,:,j)*mu;
    Htu(:,end)=Htu(:,end)-w(j)*gd(:,:,j)*a;
    Huu(end,l)=-a.'*D(:,j);
    Huu(l,end)=Huu(end,l);
    cs=1+ceil(j/6);
    Htt(c,c)=Htt(c,c)+w(j)*(a(k)*hs{j}-mu(1)*hc{1,j}-mu(cs)*hc{cs,j});
    for i=1:6
        t=c;
        if i~=k,t=[ids(i),c];end
        Htt(t,t)=Htt(t,t)-w(j)*gamma*a(i)*hd{i,j};
    end
end
Du=-U*(scaled\(V*Ftheta));
G=Ftheta.'*lm;
Hred=Htt+Htu*Du+Du.'*Htu.'+Du.'*Huu*Du;
ev=eig((Hred+Hred.')*.5);
d=sin((0:149)'+.25);
d=d/norm(d);
e2=d.'*Hred*d;
gamma_grad=Du(end,:).';
gradient=max(abs(G));
gap=max(abs([min(ev)-m.smallest_eigenvalue,max(ev)-m.largest_eigenvalue]));
kkt=max([primal;max(abs(rel(I)));abs(a.'*den-1);max(abs(G-gamma_grad))]);
assert(all(isfinite([ev;G])) && kkt<1e-7 && gap<1e-5)
assert(abs(gradient-p.gradient_inf)<1e-7 && abs(e2-m.predicted_d2)<1e-5)
[~,flag]=chol(-.5*(Hred+Hred.')-1e-9*eye(150));
report=struct('max_eigenvalue',max(ev),'min_eigenvalue',min(ev),...
    'extreme_error',gap,'direction_error',abs(e2-m.predicted_d2),...
    'max_gradient',gradient,'kkt_error',kkt,'rcond',rcond(scaled),...
    'inactive_stream_margin',inactive_stream,'inactive_resource_margin',inactive_resource,...
    'negative_with_1e_minus_9_margin',flag==0);
end
