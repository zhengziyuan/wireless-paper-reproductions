function [P,fields]=grid_model(job)
% Frozen primitive representation for either statistical ranking problem.
n=job.N;m=n-1;d=job.point;
assert(job.M==m && ismember(n,[4 6]) && job.figure==17+n/2);
assert(d>=3 && d<=(18-3*(n-4)) && job.brute_force_D==d);
assert(job.kappa==100 && job.power==1 && job.A==2);
assert(isequal(job.region_lower(:),[-1.6;-1.6]));
if n==4, high=1.6; else, high=2.4; end
assert(isequal(job.region_upper(:),[1.6;high]));
theta=job.geometry.elevation(:);phi=job.geometry.azimuth(:);
dir=[cos(theta).*sin(phi) sin(theta)];
beta=1e-4*job.geometry.distances_m(:)'.^(-2.8);
a=linspace(-1.6,1.6,d);b=linspace(-1.6,high,d);
[y,x]=ndgrid(b,a);
grid=[x(:),y(:)];
w=exp(2i*pi*(grid*dir'));
pair=nchoosek(1:m,2);z=zeros(d*d,size(pair,1));
for j=1:size(pair,1)
    z(:,j)=exp(2i*pi*(grid*(dir(pair(j,1),:)-dir(pair(j,2),:))'));
end
P=struct('beta',beta,'diffs',z,'waves',w,'factor',sqrt(100/101),'grid',grid);
v=[w,z];
parts=[real(v),imag(v)];
fields=reshape(num2hex([beta(:);P.factor;a(:);b(:);parts(:)]).',1,[]);
end
