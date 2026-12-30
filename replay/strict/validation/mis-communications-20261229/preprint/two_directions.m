function out=two_directions(data)
% Independent event sweep. Use the input phases only to verify attainability.
if nargin==0
    data=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'two.json')));
end
out=cell(numel(data),1);
for j=1:numel(data)
    r=data(j);
    f=r.state.ms1;h=r.state.ms2;
    assert(isequal(r.angles(:),[-60;60]))
    M=prod(f);N=prod(h);
    m=0:M-1;
    A=exp(1i*pi*sind(45)*(cosd([-60;60])*floor(m/f(2))+sind([-60;60])*mod(m,f(2))));
    del=angle(conj(A(1,:)).*A(2,:));
    p=(f-h+1);U=prod(p);
    q=(0:U-1)';w=0:N-1;
    idx=1+floor(q/p(2))*f(2)+mod(q,p(2))+floor(w/h(2))*f(2)+mod(w,h(2));
    assert(max(idx,[],'all')==M && min(idx,[],'all')==1)
    theta=complex(r.state.theta(:,1),r.state.theta(:,2));
    phi=complex(r.state.phi(:,1),r.state.phi(:,2));
    assert(max(abs(abs([theta;phi])-1))<1e-10)
    table=zeros(U);
    P=zeros(2,U);
    for u=1:U
        v=phi;
        v(idx(u,:))=v(idx(u,:)).*theta;
        P(:,u)=.01*abs(A*v).^2;
        for b=1:U
            % Walk from the second layer to the first. Each component
            % has exactly one root. Equal offsets leave only singletons.
            pred=zeros(1,M);terminal=true(1,M);
            if u~=b
                pred(idx(b,:))=idx(u,:);
                terminal(idx(u,:))=false;
            end
            starts=find(terminal);
            len=ones(numel(starts),1);delta=zeros(numel(starts),1);
            for c=1:numel(starts)
                ix=starts(c);s=del(ix);
                while pred(ix)>0
                    ix=pred(ix);
                    len(c)=len(c)+1;
                    s=s+del(ix);
                end
                delta(c)=s;
            end
            assert(sum(len)==M)
            table(u,b)=.01*sweep(len,delta,M)^2;
        end
    end
    assert(abs(min(max(P,[],2))-max(table,[],'all'))<1e-9)
    out{j}=struct('table',table,'powers',P);
end
end

function y=sweep(len,d,M)
d=mod(d+pi,2*pi)-pi;
first=sum(len.*exp(.5i*d./len));
step=zeros(M,1);turn=zeros(M,1);
q=0;
for j=1:numel(len)
    n=len(j);r=q+(1:n);
    turn(r)=(pi-d(j)+2*pi*(0:n-1))/n;
    step(r)=complex(0,-2*n*sin(pi/(2*n)));
    q=q+n;
end
[v,k]=sort(turn);
v=min(2*pi,max(0,v));
a=[0;v]/2;b=[v;2*pi]/2;
c=[first; first+cumsum(step(k).*exp(-.5i*v))];
peak=mod(-angle(c),2*pi);
y=max([real(c.*exp(1i*a));real(c.*exp(1i*b));abs(c(peak>=a & peak<=b))]);
end
