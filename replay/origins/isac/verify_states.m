function out = verify_states(files,contacts)
% Optional contacts come from isac-kkt/selected/visibility.py. They change
% only the slope of max(cosine,0) within roundoff at b=2. Always compute
% and retain the native angular residual before the common-side comparison.
% Independent Cartesian reconstruction. Accept either an experiment MAT
% exchange file or a cell array of them. With no input, read the 450
% public seed-1 examples through the independent review routine.
if nargin==0, out=native_review(); return; end
if nargin<2
    contacts=zeros(0,9);
else
    if ischar(contacts)||isstring(contacts)
        contacts=readmatrix(contacts,'NumHeaderLines',1,'Delimiter',',');
    end
    if isempty(contacts),contacts=zeros(0,9);end
    assert(size(contacts,2)==9 && all(isfinite(contacts(:))))
    assert(size(unique(contacts(:,1:4),'rows'),1)==size(contacts,1))
    assert(all(ismember(contacts(:,3),[1 2])) && all(abs(contacts(:,5))<=1.0001e-14))
end
seen=0; slopes=zeros(0,7); original=0;
if ischar(files)||isstring(files), files=cellstr(files); end
home=fileparts(mfilename('fullpath'));
keys={'rate','nmse','utility','inv','overlap','power_error','modulus','box',...
    'w_residual','phase_residual','rotation_residual'};
bank=cell(8,6);
data=struct('id',{},'n',{},'err',{},'means',{},'margins',{});
peak=zeros(1,numel(keys));
n=0;
for j=1:numel(files)
    if isstruct(files{j})
        pack=files{j};
    else
        pack=load(files{j},'jobs','keys');
    end
    columns=cellfun(@(name)find(strcmp(name,pack.keys)),keys);
    for h=1:numel(pack.jobs)
        row=pack.jobs{h};
        c=double(row.config);
        m=c(1)*c(2); k=c(3);
        mm=m; kk=k;
        matched=numel(c)==10&&c(10)==1;
        if matched
            mm=8;
            if c(1)==1, kk=3; else, kk=6; end
        else
            assert(numel(c)==9||(numel(c)==10&&c(10)==2));
        end
        if isempty(bank{mm,kk})
            file=fullfile(home,'draws',sprintf('m%dk%d.csv',mm,kk));
            bank{mm,kk}=readmatrix(file,'FileType','text','Delimiter',',');
            assert(isequal(bank{mm,kk}(:,1),(1:100)'));
        end
        stats=row.records;
        assert(size(row.w,1)==size(stats,1));
        z=zeros(size(stats,1),numel(columns));
        guard=inf(size(stats,1),1);
        for i=1:size(stats,1)
            w=reshape(row.w(i,:,:),m,m+k);
            p=reshape(row.phase(i,:),36,1);
            r=reshape(row.angle(i,:),6,1);
            sample=bank{mm,kk}(stats(i,1),:);
            if matched
                raw=sample(2+2*mm*kk:end);
                % Match both user-path prefixes and keep the common bridge.
                sample=[stats(i,1), zeros(1,2*m*k),raw(1:8*k),...
                        raw(8*kk+1:8*(kk+k)),raw(end-11:end)];
            end
            [z(i,:),guard(i)]=physical(c,sample,w,p,r,[]);
            num=stats(i,1);
            bare=z(i,end);
            expected=stats(i,columns(end));
            original=max(original,abs(bare-expected)/max(1,abs(expected)));
            selected=contacts(contacts(:,1)==double(row.id)&contacts(:,2)==num,:);
            if ~isempty(selected)
                assert(c(4)==2 && guard(i)<1.4e-14)
                % Evaluate the physical field once on each side convention.
                % First use the archived NumPy sign, then the independently
                % recomputed sign at higher arithmetic precision.
                common=physical(c,sample,w,p,r,selected(:,[3:5 7:9]));
                exact=physical(c,sample,w,p,r,selected(:,[3 4 6:9]));
                assert(isequal(z(i,1:10),common(1:10))&&isequal(z(i,1:10),exact(1:10)))
                z(i,end)=common(end);
                slopes(end+1,:)=[double(row.id),num,guard(i),bare,expected,common(end),exact(end)]; %#ok<AGROW>
                seen=seen+size(selected,1);
            end
        end
        ref=stats(:,columns);
        assert(all(isfinite(z(:)))&&all(isfinite(ref(:))));
        err=max(abs(z-ref)./max(1,abs(ref)),[],1);
        assert(all(err(1:8)<1e-8),'physical score %d, error %.4g',row.id,max(err(1:8)));
        if any(err(9:11)>=1e-6)
            [~,who]=max(max(abs(z(:,9:11)-ref(:,9:11))./max(1,abs(ref(:,9:11))),[],2));
            error('Residual at setting %d, seed %d. Errors %.4g %.4g %.4g, min cosine %.5g', ...
                row.id,stats(who,1),err(9),err(10),err(11),guard(who))
        end
        assert(max(max(z(:,6:8)))<1e-9&&min(min(z(:,4:5)))>0,'physical domain');
        if c(4)==0 && c(9)==0, assert(min(guard)>5e-10,'visibility margin'); end
        data(end+1)=struct('id',double(row.id),'n',size(z,1),'err',err,...
            'means',mean(z(:,1:3),1),'margins',min(guard)); %#ok<AGROW>
        peak=max(peak,err); n=n+size(z,1);
    end
end
assert(n>0&&numel(unique([data.id]))==numel(data));
out=struct('ids',[data.id],'count',n,'checked',numel(data),'cases',data,...
    'keys',{keys},'peak',peak,'release',version('-release'));
if nargin>=2
    assert(seen==size(contacts,1))
    out.contacts=seen;
    out.slopes=slopes;
    out.raw_max=original;
end
end


function [fields,margin]=physical(c,row,w,t,r,signs)
if isempty(signs),signs=zeros(0,6);end
m=c(1)*c(2); k=c(3); b=c(4); P=10^((c(5)-30)/10); rho=c(6);
bound=(pi/180)*[c(7)*ones(3,1);max(0,c(8))*ones(3,1)];
on=c(8)>=0; old=c(9)~=0;
% Reconstruct the user and bridge paths directly from the real samples.
draw=row(2+2*m*k:end);
U=reshape(draw(1:16*k),8,[]);
v=draw(16*k+1:end);
Bdir=ray(reshape(U(1:4,1:k),2,[]));
Rdir=ray(reshape(U(1:4,k+1:end),2,[]));
tap=(U(5:6,:)+1i*U(7:8,:))/sqrt(4);
h=.1*tap(:,1:k); g=.01*tap(:,k+1:end);
if numel(c)==10&&c(10)==2, g(:)=0; end
br=.05*(v(9:10)+1i*v(11:12));
if ~on, br(:)=0; end
[az,el]=meshgrid(-180:36:180,-45:18:45);
d=((az>=18 & az<=36 & el>=18 & el<=36) | (az>=126 & az<=144 & el>=0 & el<=18));
desired=double(d(:));
s=[cosd(el(:)).*cosd(az(:)),cosd(el(:)).*sind(az(:)),sind(el(:))]';
ub=[Bdir,s,ray(reshape(v([1 2 5 6]),2,[]))];
ur=[Rdir,s,ray(reshape(v([3 4 7 8]),2,[]))];
[B,dB,mb]=array(c(1),c(2),r(1:3),0,ub,b,old,h,signs(signs(:,1)==1,2:end));
[R,dR,mr]=array(6,6,r(4:6),10,ur,b,old,g,signs(signs(:,1)==2,2:end));
margin=mb;
if on, margin=min(mb,mr); end
A=B(:,end-1:end); S=R(:,end-1:end);
C=(A.*br)*S';
G=R(:,1:end-2); H=B(:,1:end-2);
F=H+C*(t.*G);
Y=F'*w;
J=abs(Y).^2;
idx=1:(k+67):(1+(k-1)*(k+67));
sig=J(idx).'; J(idx)=0;
inter=.001+sum(J(1:k,:),2);
sinr=sig./inter;
rate=sum(log2(1+sinr));
p=sum(J(k+1:end,:),2);
assert(desired'*p>0&&p'*p>0);
alpha=(p'*p)/(desired'*p);
err=p-alpha*desired;
den=alpha^2*(desired'*desired);
nmse=(err'*err)/den;
% Derivatives via forward perturbations of all six rotation matrices.
q=1./(log(2)*(sig+inter));
D=[-sinr.*q;-2*rho*err/den].*ones(1,size(w,2));
D(idx)=q;
D=2*D.*Y;
gw=F*D;
lambda=max(0,real(w(:)'*gw(:))/(w(:)'*w(:)));
rw=sqrt(P)*norm(gw-lambda*w,'fro');
ph=imag(conj(t).*sum((C'*w*D').*conj(G),2));
rt=norm(ph)/sqrt(numel(t));
grad=zeros(6,1);
for j=1:3
    Z=dB(:,:,j);
    L=Z(:,1:end-2)+(Z(:,end-1:end).*br)*(S'*(t.*G));
    Z=dR(:,:,j);
    T=(A.*br)*(Z(:,end-1:end)'*(t.*G))+C*(t.*Z(:,1:end-2));
    grad(j)=real(sum(sum(conj(D).*(L'*w))));
    grad(j+3)=real(sum(sum(conj(D).*(T'*w))));
end
grad((r>=bound & grad>0)|(r<=-bound & grad<0))=0;
fields=[rate,nmse,rate-rho*nmse,1/alpha,desired'*p,abs(w(:)'*w(:)-P),...
    max(abs(abs(t)-1)),max([0;abs(r)-bound]),rw,rt,norm(grad)];
end


function u=ray(pair)
x=2*pi*pair(1,:)-pi;
y=(2*pi/3)*pair(2,:)-pi/3;
u=[cos(x).*cos(y);sin(x).*cos(y);sin(y)];
end


function [a,da,margin]=array(m,n,r,shift,u,b,old,coeff,signs)
[ax,ay]=ndgrid((1:m)-(m+1)/2,(1:n)-(n+1)/2);
coords=.05*[ax(:),ay(:),zeros(m*n,1)];
x=cos(r); y=sin(r);
X=[1 0 0;0 x(1) -y(1);0 y(1) x(1)];
Y=[x(2) 0 y(2);0 1 0;-y(2) 0 x(2)];
Z=[x(3) -y(3) 0;y(3) x(3) 0;0 0 1];
dX=[0 0 0;0 -y(1) -x(1);0 x(1) -y(1)];
dY=[-y(2) 0 x(2);0 0 0;-x(2) 0 -y(2)];
dZ=[-y(3) -x(3) 0;x(3) -y(3) 0;0 0 0];
O=X*Y*Z;
dO=cat(3,dX*Y*Z,X*dY*Z,X*Y*dZ);
pos=coords*O'+[shift 0 0];
cosine=O(:,3)'*u;
margin=min(abs(cosine));
side=cosine>0;
for j=1:size(signs,1)
    ix=signs(j,1); other=signs(j,2);
    assert(b==2 && max(abs(signs(j,3:5)-r'))<3e-15)
    assert(abs(other)<=1.4e-14 && abs(cosine(ix)-other)<3e-15)
    side(ix)=other>0;
end
steering=exp((20i*pi)*(pos*u));
gain=sqrt(2*(1+b))*max(cosine,0).^(b/2);
if ~old, gain(cosine<=0)=0; end
v=steering.*gain;
a=combine(v,coeff);
da=zeros([size(a),3]);
for j=1:3
    slope=dO(:,3,j)'*u;
    amp=sqrt(2*(1+b))*(b==2)*side.*slope;
    dv=steering.*amp+(20i*pi)*v.*((coords*dO(:,:,j)')*u);
    da(:,:,j)=combine(dv,coeff);
end
end


function h=combine(v,taps)
n=2*size(taps,2);
u=v(:,1:n).*taps(:).';
h=[u(:,1:2:n)+u(:,2:2:n),v(:,n+1:end)];
end
