function [candidates,report]=count_ris(input)
% Select phases independently on the six Figure 16 reconstructions.
% Optional input holds 63 external candidates for independent checking.
j=0;p=10^(-73.88/10);
report=zeros(63,5);
[x,y]=ndgrid(0:9,0:9);xy=[y(:).';x(:).'];
for n=1:6
    a=linspace(0,90,n)';
    if n==1,a=45;end
    S=exp(2i*pi/3*sind(50)*[cosd(a) sind(a)]*xy);
    for k=1:n
        c=S([k setdiff(1:n,k)],:);
        for b=[1 2 0]
            w=zeros(n-1,1);best=0;limit=Inf;
            for trial=1:240
                [r,v]=support(c(1,:)-w.'*c(2:end,:),b);
                ub=p*norm([r+1e-8;abs(w)/p^.25],4/3)^4;
                y=c*v; interference=1+p*sum(abs(y(2:end)).^4);
                lb=p*abs(y(1))^4/interference;
                if ub<limit,limit=ub;chosen=w;end
                if lb>best,best=lb;point=v;end
                if 10*log10(limit/best)<3e-9,break,end
                update=p*y(1)*conj(y(2:end)).*abs(y(2:end)).^2/interference;
                w=.6*w+.4*update;
            end
            assert(best<=limit)
            j=j+1;
            candidates(j)=struct('bits',b,'count',n,'target',k-1,'value',best,'limit',limit,...
                'phase',[real(point),imag(point)],'weights',[real(chosen),imag(chosen)],'trials',trial);
            if nargin>0
                d=input(j);
                assert(d.target==k-1 && d.count==n && d.bits==b)
                z=complex(d.phase(:,1),d.phase(:,2));
                wt=zeros(n-1,1);
                if n>1
                    z0=reshape(d.weights,[],2);
                    wt=complex(z0(:,1),z0(:,2));
                end
                f=c*z;
                value=p*abs(f(1))^4/(1+p*sum(abs(f(2:end)).^4));
                r=support(c(1,:)-wt.'*c(2:end,:),b);
                cap=p*norm([r+1e-8;abs(wt)/p^.25],4/3)^4;
                assert(max(abs(abs(z)-1))<1.e-10 && (~b || max(abs(z.^(2^b)-1))<1.e-10))
                assert(abs(d.value-value)<1e-9 && abs(d.limit-cap)<1e-9)
                report(j,:)=[n k-1 b abs(d.value-value) abs(d.limit-cap)];
            end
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
