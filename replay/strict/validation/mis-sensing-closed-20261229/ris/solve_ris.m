function candidates=solve_ris()
% Per-target phase design and supporting weight. No Python input is used.
a=[0 90 0 90];e=[30 30 70 70];
[x,y]=ndgrid(0:9,0:9);
S=exp(2i*pi/3*sind(e(:)).*(cosd(a(:))*y(:).'+sind(a(:))*x(:).'));
j=0;
for dbm=15:3:30
    p=10^((dbm-30)/10)*10^(-73.88/10);
    for k=1:4
        c=S([k setdiff(1:4,k)],:);
        for b=[1 2 0]
            w=zeros(3,1);best=0;limit=Inf;
            for trial=1:240
                [r,v]=support(c(1,:)-w.'*c(2:4,:),b);
                ub=p*norm([r+1e-8;abs(w)/p^.25],4/3)^4;
                y=c*v; interference=1+p*sum(abs(y(2:4)).^4);
                lb=p*abs(y(1))^4/interference;
                if ub<limit,limit=ub;chosen=w;end
                if lb>best,best=lb;point=v;end
                if 10*log10(limit/best)<3e-9,break,end
                update=p*y(1)*conj(y(2:4)).*abs(y(2:4)).^2/interference;
                w=.6*w+.4*update;
            end
            assert(best<=limit)
            j=j+1;
            candidates(j)=struct('bits',b,'dbm',dbm,'target',k-1,'value',best,'limit',limit,...
                'phase',[real(point),imag(point)],'weights',[real(chosen),imag(chosen)],'trials',trial);
        end
    end
end
end

function [r,v]=support(z,b)
if b==0
    v=exp(-1i*angle(z(:)));
    r=sum(abs(z));
    return
end
% Advance clockwise from the phase of a generic test direction.
h=2*pi/(2^b);
t=-sqrt(2)/7;
v=exp(-1i*h*floor((angle(z(:))-t)/h+.5));
u=z(:).*v;
hit=mod(t+h/2-angle(u),h);
[~,order]=sort(hit);
trial=sum(u)+[0;cumsum((exp(-1i*h)-1)*u(order))];
[~,ix]=max(abs(trial));
v(order(1:ix-1))=exp(-1i*h)*v(order(1:ix-1));
r=abs(z*v);
end
