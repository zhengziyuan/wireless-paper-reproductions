function out=check_lattice()
% Independent physical check of a discrete actuator perturbation.
folder=fileparts(mfilename('fullpath'));
root=fullfile(fileparts(fileparts(folder)),'isac');
samples=readmatrix(fullfile(root,'draws','m4k2.csv'),'Delimiter',',');
assert(isequal(samples(:,1),(1:100)'))
maxerr=zeros(1,4);
counts=0;
stats=zeros(2,4,4);
spacing=[.01,.1,1,5];
idx=[12 42];
for g=1:2
    exponent=(g-1)*2;
    for i=1:100
        f=fullfile(folder,'results',sprintf('case-%02d-%03d.json',idx(g),i));
        z=jsondecode(fileread(f));
        assert(z.id==idx(g)&&z.seed==i&&numel(z.rows)==4)
        a=z.input.angles(:);
        x=samples(i,:);
        nominal=score(x,z.input,a,exponent);
        for l=1:4
            v=one(z.rows,l);
            assert(v.tick==spacing(l))
            u=a*(180/pi/v.tick);
            lo=floor(u+1e-9);
            hi=ceil(u-1e-9);
            d=v.selected(:);
            p=v.nearest(:);
            assert(all(d==round(d))&&all(p==round(p)))
            assert(all((abs(d-lo)<1e-8 | abs(d-hi)<1e-8 | abs(d-u)<1+1e-9))||all(d==0))
            assert(all(abs(p-u)<=.5+1e-9))
            r=p*v.tick*pi/180;
            s=d*v.tick*pi/180;
            assert(max(abs(s-v.state.angles(:)))<1e-12)
            nearest=score(x,z.input,r,exponent);
            neighbor=score(x,z.input,s,exponent);
            adjusted=score(x,v.state,s,exponent);
            matrix=[nominal;nearest;neighbor;adjusted];
            compared=[v.base(:)';v.rounding(:)';v.choice(:)';v.final(:)'];
            assert(all(isfinite(matrix),'all') && min(matrix([1 3 4],4))>0)
            maxerr=max(maxerr,max(abs(matrix-compared),[],1));
            assert(adjusted(1)>=neighbor(1)-1e-8)
            if v.nearest_safe, assert(neighbor(1)>=nearest(1)-1e-8), end
            stats(g,l,:)=stats(g,l,:)+reshape(matrix(:,1),1,1,4)/100;
            counts=counts+1;
        end
    end
end
assert(counts==800&&max(maxerr)<1e-7)
out=struct('draws',counts,'errors',maxerr,'means',stats);
end

function result=score(row,data,r,exponent)
w=reshape(complex(data.w(1,:),data.w(2,:)),6,4).';
theta=complex(data.phase(1,:),data.phase(2,:)).';
assert(isequal(size(r),[6 1]))
assert(abs(norm(w,'fro')^2-1)<1e-10 && max(abs(abs(theta)-1))<1e-10)
assert(max(abs(r))<=pi/2+1e-10)
raw=reshape(row(18:49),8,4);
v=row(50:end);
coeff=(raw(5:6,:)+1i*raw(7:8,:))/2;
[az,el]=meshgrid(-180:36:180,-45:18:45);
directions=[cosd(az(:)).*cosd(el(:)) sind(az(:)).*cosd(el(:)) sind(el(:))]';
fixed=panel(r(1:3),2,[0;0;0],[rays(raw(1:4,1:2)) directions rays(v([1 2 5 6]))],exponent);
ris=panel(r(4:6),6,[10;0;0],[rays(raw(1:4,3:4)) directions rays(v([3 4 7 8]))],exponent);
coupling=zeros(4,36);
for j=1:2
    coupling=coupling+.05*complex(v(8+j),v(10+j))*fixed(:,70+j)*ris(:,70+j)';
end
G=coupling.*theta.';
beams=fixed(:,5:70)+G*ris(:,5:70);
powers=sum(abs(beams'*w).^2,2);
chosen=((az(:)==36 & el(:)==27)|(az(:)==144 & el(:)==9));
masked=double(chosen);
assert(nnz(chosen)==2)
alpha=(powers'*masked)/max(1e-100,powers'*powers);
error=norm(masked-alpha*powers)^2/2;
rate=0;
for j=1:2
    ix=(2*j-1):(2*j);
    field=.1*fixed(:,ix)*coeff(:,j)+.01*G*ris(:,ix)*coeff(:,j+2);
    y=abs(field'*w).^2;
    den=.001+sum(y([1:j-1 j+1:end]));
    rate=rate+log2(1+y(j)/den);
end
result=[rate-10*error,rate,error,sum(powers(chosen))];
end

function F=panel(a,n,origin,U,exponent)
c=cos(a);s=sin(a);
Q=[1 0 0;0 c(1) -s(1);0 s(1) c(1)]*[c(2) 0 s(2);0 1 0;-s(2) 0 c(2)]*...
  [c(3) -s(3) 0;s(3) c(3) 0;0 0 1];
u=Q'*U;
[t,b]=ndgrid((1:n)-(n+1)/2);
cycles=.5*(t(:)*u(1,:)+b(:)*u(2,:))+10*origin'*U;
if exponent==0
    ampl=sqrt(2)*(u(3,:)>1e-12);
else
    assert(exponent==2)
    ampl=sqrt(6)*max(u(3,:),0);
end
F=exp(2i*pi*cycles).*ampl;
end

function v=rays(bits)
p=reshape(bits,2,[]);
a=2*pi*(p(1,:)-.5);e=2*pi/3*(p(2,:)-.5);
v=[cos(a).*cos(e);sin(a).*cos(e);sin(e)];
end

function q=one(z,i)
if iscell(z),q=z{i};else,q=z(i);end
end
