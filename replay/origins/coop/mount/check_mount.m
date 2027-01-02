function report=check_mount(profile,root)
%CHECK_MOUNT Validate one optional mounting profile, including every dual pair.
% Use 'front', 'rotated', 'tilted' or 'narrow'. 'guarded' checks the AP repairs.
if nargin<1,profile='tilted';end
if nargin<2,root=fileparts(mfilename('fullpath'));end
assert(ismember(string(profile),["front","rotated","tilted","narrow","guarded"]))
old=path;
cleaner=onCleanup(@()path(old));
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin')
poses=jsondecode(fileread(fullfile(root,'geometry.json')));
assert(numel(poses)==6)
changed=strcmp(profile,'guarded');
if changed
    files=[dir(fullfile(root,'steps','sphere-*.json'));dir(fullfile(root,'steps','narrow-*.json'))];
    assert(numel(files)==4)
else
    files=dir(fullfile(root,'states',profile,'cases-*.json'));
end
report=struct('profile',profile,'cases',0,'endpoints',0,'maxima',zeros(1,7),...
              'orientation_error',0,'certificate_error',0);
ids=false(2,120);
for k=1:numel(files)
    rows=jsondecode(fileread(fullfile(files(k).folder,files(k).name)));
    for j=1:numel(rows)
        row=rows(j);
        s=row.settings;
        group=1+(s.single~=0);
        ix=row.id+1;
        assert(s.signed && s.cells==25 && ~ids(group,ix))
        if changed
            assert(strcmp(row.profile,'sphere') || strcmp(row.profile,'narrow'))
            assert(isequal(strcmp(row.profile,'narrow'),ix==67))
        else
            assert(strcmp(row.profile,profile))
        end
        ids(group,ix)=true;
        report.cases=report.cases+1;
        [x,err,cert]=build(s,row.profile,poses);
        report.orientation_error=max(report.orientation_error,err);
        report.certificate_error=max(report.certificate_error,cert);
        names=fieldnames(row.methods);
        if changed
            assert(numel(names)==1+2*(group==1) && isfield(row.methods,'AP_AO'))
            assert(all(strcmp(names,'AP_AO')|endsWith(names,'PA')))
        else
            assert(numel(names)==2+6*(group==1))
        end
        for i=1:numel(names)
            diffs=beam_check(row,names{i},x);
            assert(all(isfinite(diffs)))
            report.maxima=max(report.maxima,diffs);
            report.endpoints=report.endpoints+1;
        end
    end
end
if changed
    assert(isequal(find(ids(1,:)),[7 67]) && isequal(find(ids(2,:)),[80 87]))
    assert(report.cases==4 && report.endpoints==8)
else
    assert(nnz(ids(1,:))==24 && all(ids(2,1:96)) && report.cases==120 && report.endpoints==384)
end
assert(report.certificate_error<1e-8 && report.orientation_error<1e-6 && max(report.maxima)<5e-4)
end

function [x,err,cert]=build(s,profile,poses)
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
lat=[-2.5 0 1.25 2.5];
cert=0;
power=1;
if strcmp(profile,'rotated') || strcmp(profile,'sphere'),power=0;end
if strcmp(profile,'narrow'),power=3;end
for u=1:6
    user=cart(latitude(u),longitude(u),0);
    p=cart(latitude(u),longitude(u)+.001,0);
    out=(user-p)/norm(user-p);
    L=zeros(3,4);
    for k=1:4
        v=cart(lat(k),100,550000)-p;
        L(:,k)=v/norm(v);
    end
    angles=poses(u);
    w=angles.dual(:);
    assert(min(w)>=0 && abs(sum(w)-1)<1e-10 && angles.user==u)
    d=L*w;
    ub=(norm(d)+out.'*d)/2;
    candidate=out+d/norm(d);
    candidate=candidate/norm(candidate);
    f=min(L.'*candidate)*(out.'*candidate);
    cert=max([cert,abs(ub-f),abs(ub-angles.upper),max(abs(candidate-angles.normal(:)))]);
    if strcmp(profile,'front') || strcmp(profile,'sphere'),normal=out;else,normal=candidate;end
    qr=array(normal,[0;0;1],5,s.cells/5);
    leg=vecnorm(user-p-qr);
    factor=@(v)(normal.'*v/norm(v))*(out.'*normal);
    assert(factor(geo-p)>0)
    x.gr_gain(u)=x.gr_gain(u)*factor(geo-p)^power;
    x.r(u,:)=rot(leg);
    x.gd(u)=rot(norm(geo-user));
    x.gr(u,:)=rot(norm(geo-p))*local(geo-p,qr);
    for j=1:numel(sat)
        a=cart(sat(j),100,550000);
        qt=.25*array(-a,[1;0;0],n,m);
        x.d(j,u,:)=rot(norm(user-a))*local(user-a,qt);
        x.a(j,u,:)=rot(norm(p-a))*local(p-a,qt);
        x.t(j,:)=rot(norm(gt-a))*local(gt-a,qt);
        assert(factor(a-p)>0)
        x.nr(j,u)=x.nr(j,u)*factor(a-p)^power;
        x.b(j,u,:)=local(a-p,qr);
    end
end
err=max([max(abs(x.a-old.a),[],'all'),max(abs(x.d-old.d),[],'all'),...
         max(abs(x.t-old.t),[],'all'),max(abs(x.gd-conj(old.gd)))]);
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

% The dense replay below uses the same physical identities as
% ../propagation/check_wave.m with the newly constructed link gains.
function diffs=beam_check(row,name,x)
s=row.settings;
rec=row.methods.(name);
[Ns,~,N]=size(x.d);
K=10^(s.leo_db/10);
A=10^(s.ground_db/10);
M=s.cells;
ap=startsWith(name,'AP');
fast=contains(name,'TTS');
if endsWith(name,'NoRIS')
    phi=ones(6,M);
    rv=0;
else
    if endsWith(name,'PA'), theta=row.methods.AP_AO.angles; else, theta=rec.angles; end
    phi=exp(1i*theta);
    rv=.004/(1+A);
end
assert(isequal(size(phi),[6 M]))
p=reshape(rec.coeff,Ns,6);
rho=rec.rho(:);
price=rec.t(:);
assert(min([p(:);rho;price])>=0 && abs(sum(rho)-1)<1e-8 && abs(sum(price)-1)<1e-8)
r=sqrt(rv*A)*x.r.*phi;
geo=sqrt(1000/1001*x.gn).*x.gd+sqrt(1000/1001*x.gr_gain).*sum(x.gr.*r,2);
z=1+abs(geo).^2+(x.gn+x.gr_gain*M*rv*(A+1001))/1001;
price=price./z;
numerator=zeros(6,1);
watts=zeros(Ns,1);
leak=0;
fraction=0;
for j=1:Ns
    T=x.ng(j)/(1+K)*(eye(N)+K*x.t(j,:).'*conj(x.t(j,:)));
    R=rho(j+1)*eye(N)/s.power+rho(1)*T/s.limit;
    Q=zeros(N,N,6);
    H=zeros(N,6);
    fourth=zeros(6,1);
    for u=1:6
        av=x.nr(j,u)/(1+K);
        U=sqrt(K*av)*reshape(x.a(j,u,:),N,1)*reshape(x.b(j,u,:),1,M);
        add=U*r(u,:).';
        h=sqrt(K*x.nn(j,u)/(1+K))*reshape(x.d(j,u,:),N,1)+add;
        H(:,u)=h;
        B=rv*(U*U');
        f=x.nn(j,u)/(1+K)+av*M*rv*(1+A);
        Q(:,:,u)=h*h'+B+f*eye(N);
        R=R+price(u)*Q(:,:,u);
        if fast
            % E[||h||^4] from the conditional field and its random variance.
            q=norm(h)^2+real(trace(B));
            second=q^2+norm(B,'fro')^2+2*real(h'*B*h);
            mixed=q*f+av*rv*real(trace(B)+2*h'*add);
            f2=f^2+av^2*M*rv^2*(1+2*A);
            fourth(u)=second+2*(N+1)*mixed+N*(N+1)*f2;
        end
    end
    if ap
        V=R\H;
        V=V./vecnorm(V);
    else
        V=H;
    end
    for u=1:6
        if fast
            C=Q(:,:,u);
            desired=real(trace(C))^2;
        else
            C=V(:,u)*V(:,u)';
            desired=abs(H(:,u)'*V(:,u))^2;
        end
        tx=real(trace(C));
        gt=real(trace(T*C));
        costs=real(reshape(Q,N*N,6)'*C(:));
        if fast, costs(u)=fourth(u); end
        cost=price.'*costs+rho(1)*gt/s.limit+rho(j+1)*tx/s.power;
        fraction=max(fraction,price(u)*desired/cost);
        z=z+p(j,u)*costs;
        numerator(u)=numerator(u)+p(j,u)*desired;
        watts(j)=watts(j)+p(j,u)*tx;
        leak=leak+p(j,u)*gt;
    end
end
assert(fraction<1 && fraction>0 && all(z>numerator))
sinr=numerator./(z-numerator);
upper=fraction/(1-fraction);
diffs=[max(abs(sinr-rec.sinr(:))),abs(min(sinr)-rec.value),abs(upper-rec.upper),...
    max(abs(watts-rec.power(:))),abs(leak-rec.gt),max(0,max(watts)-s.power),max(0,leak-s.limit)];
end
