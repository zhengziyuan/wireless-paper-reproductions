function [flat,focus,meanPanel]=cell_response(L)
% Accumulate residual phase using tangential distance plus curvature.
[x,y]=meshgrid(((1:200)-100.5)/100,((1:(20*L))-10*L-0.5)/100);
offset=[x(:)*cos(pi/4),y(:),x(:)*sin(pi/4)];
phi=(0:5)'*pi/3;
centre=[8000 0 -5];
users=centre+10*[cos(phi) sin(phi) zeros(6,1)];
tx=[0 0 550000];
alpha=-2i*pi/.025;
flat=complex(zeros(6,25));focus=flat;meanPanel=flat;
for j=1:25
    v=(floor((j-1)/5)-2)*2*sin(pi/4);
    a=[8400+v,(mod(j-1,5)-2)*.2*L,v];
    e=relative(offset,a-tx);
    f=relative(offset,a-centre);
    for u=1:6
        d=relative(offset,a-users(u,:));
        flat(u,j)=mean(exp(alpha*e).*exp(alpha*d));
        focus(u,j)=mean(exp(alpha*d).*exp(-alpha*f));
        meanPanel(u,j)=.04*L/sqrt(2)*exp(alpha*norm(a-users(u,:)));
    end
end
end

function y=relative(cells,v)
base=norm(v);
linear=cells*(v.'/base);
lateral=sum((cells-linear.*(v/base)).^2,2);
tmp=base+linear;
y=linear+lateral./(sqrt(tmp.^2+lateral)+tmp);
end
