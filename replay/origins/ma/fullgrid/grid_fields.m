function p = grid_fields(geometry,n,d,index)
%GRID_FIELDS Form the finite statistical model from the recovered layout.
% Layouts are numbered from zero. Positions use wavelength units.
assert(ismember(n,[4 6]) && ismember(d,3:18-3*(n-4)) && ismember(index,0:49))
m=n-1;
factor=sqrt(100/101);
if n==4,height=1.6;else,height=2.4;end
u=reshape(geometry.folded(index+1,1:m,:),m,2);
gain=geometry.gain(index+1,1:m);
assert(all(isfinite(u),'all') && all(vecnorm(u,2,2)<=1+1e-12))
assert(all(gain>0) && all(gain<1000))
a=linspace(-1.6,1.6,d);
b=linspace(-1.6,height,d);
[y,x]=ndgrid(b,a);
grid=[x(:),y(:)];
waves=exp((2i*pi)*(grid*u.'));
pairs=nchoosek(1:m,2);
diffs=zeros(d*d,size(pairs,1));
for i=1:size(pairs,1)
    angle=u(pairs(i,1),:)-u(pairs(i,2),:);
    diffs(:,i)=exp((2i*pi)*(grid*angle.'));
end
p=struct('grid',grid,'beta',gain*1e-11,'factor',factor,...
         'waves',waves,'diffs',diffs);
end
