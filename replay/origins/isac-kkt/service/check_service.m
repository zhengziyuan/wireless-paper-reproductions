function out=check_service(nested)
if nargin<1,nested=false;end
source='results';
if nested==1, source='nested'; end
if nested==2, source='margin'; end
assert(ismember(double(nested),[0 1 2]))
% Compare raw beam power at both marked directions to the same-channel
% reference. This check does not use the constrained optimizer.
folder=fileparts(mfilename('fullpath'));
root=fullfile(fileparts(fileparts(folder)),'isac');
samples=readmatrix(fullfile(root,'draws','m4k2.csv'),'Delimiter',',');
assert(isequal(samples(:,1),(1:100)'))
index=[46 43 45 42];
limits=pi/2*[0 0;1 0;0 1;1 1];
gains=zeros(100,4);
peak=zeros(1,4);
weak=zeros(1,4);
for i=1:100
    z=jsondecode(fileread(fullfile(folder,source,sprintf('seed-%03d.json',i))));
    assert(z.seed==i)
    a=score(samples(i,:),z.reference,[0 0]);
    peak=max(peak,abs(a-z.baseline(:)'));
    for j=1:4
        row=one(z.data,j);
        assert(row.id==index(j))
        b=score(samples(i,:),row.solution,limits(j,:));
        err=abs(b-row.metrics(:)');
        peak=max(peak,err);
        assert(b(1)>=a(1)-2e-8)
        scale=max(abs(a(2:4)),[.1 1 1]);
        delta=(b(2:4)-a(2:4))./scale;
        assert(min(delta)>-2e-8)
        weak(j)=min(weak(j),min(delta));
        gains(i,j)=b(1);
    end
end
if nested
    assert(all(gains(:,4)>=max(gains(:,1:3),[],2)-2e-8))
end
diff=gains-gains(:,1);
assert(max(peak)<1e-7)
out=struct('references',100,'cases',400,'scores',mean(gains),'contrasts',mean(diff),...
    'errors',peak,'se',std(diff)/10,'slack',weak);
end

function result=score(row,data,limits)
w=reshape(complex(data.w(1,:),data.w(2,:)),6,4).';
theta=complex(data.phase(1,:),data.phase(2,:)).';
r=data.angles(:);
assert(abs(norm(w,'fro')^2-1)<1e-10 && max(abs(abs(theta)-1))<1e-10)
assert(all(abs(r)<=repelem(limits(:),3)+1e-10))
raw=reshape(row(18:49),8,4);
v=row(50:end);
coeff=(raw(5:6,:)+1i*raw(7:8,:))/2;
[az,el]=meshgrid(-180:36:180,-45:18:45);
directions=[cosd(az(:)).*cosd(el(:)) sind(az(:)).*cosd(el(:)) sind(el(:))]';
fixed=panel(r(1:3),2,[0;0;0],[rays(raw(1:4,1:2)) directions rays(v([1 2 5 6]))]);
ris=panel(r(4:6),6,[10;0;0],[rays(raw(1:4,3:4)) directions rays(v([3 4 7 8]))]);
coupling=zeros(4,36);
for j=1:2
    coupling=coupling+.05*complex(v(8+j),v(10+j))*fixed(:,70+j)*ris(:,70+j)';
end
G=coupling.*theta.';
beams=fixed(:,5:70)+G*ris(:,5:70);
powers=sum(abs(beams'*w).^2,2);
chosen=((az(:)==36 & el(:)==27)|(az(:)==144 & el(:)==9));
masked=double(chosen);
assert(nnz(chosen)==2 && sum(powers(chosen))>0.)
alpha=(powers'*masked)/(powers'*powers);
error=norm(masked-alpha*powers)^2/2;
rate=0;
for j=1:2
    ix=(2*j-1):(2*j);
    field=.1*fixed(:,ix)*coeff(:,j)+.01*G*ris(:,ix)*coeff(:,j+2);
    y=abs(field'*w).^2;
    den=.001+sum(y([1:j-1 j+1:end]));
    rate=rate+log2(1+y(j)/den);
end
result=[rate,-error,powers(chosen).'];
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
