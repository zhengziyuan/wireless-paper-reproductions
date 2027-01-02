function report=check_two_rays()
%CHECK_TWO_RAYS Reconstruct paths in the recovered coordinate convention.
% The sweep below is shared with the earlier two_directions.m. Coordinates,
% coincident directions, the fixed case and the attained fields are explicit.
home=fileparts(mfilename('fullpath'));
rows=jsondecode(fileread(fullfile(home,'two-rays.json')));
assert(numel(rows)==14)
pairs=0;values=0;err=zeros(1,4);
for t=1:numel(rows)
    if iscell(rows),r=rows{t};else,r=rows(t);end
    f=r.first(:);h=r.second(:);
    k=r.users;
    M=prod(f);N=prod(h);
    assert(k==2 || (k==4&&f(1)==1))
    az=linspace(-60,60,k)';
    m=0:M-1;
    A=exp(1i*pi*sind(45)*(sind(az)*floor(m/f(2))+cosd(az)*mod(m,f(2))));
    if k==4
        err(1)=max(err(1),max(abs(A(1:2,:)-A(4:-1:3,:)),[],'all'));
    end
    del=angle(conj(A(1,:)).*A(2,:));
    if N==0
        idx=zeros(1,0);theta=[];U=1;
    else
        side=f-h+1;U=prod(side);
        q=(0:U-1)';w=0:N-1;
        idx=1+floor(q/side(2))*f(2)+mod(q,side(2))+floor(w/h(2))*f(2)+mod(w,h(2));
        assert(max(idx,[],'all')==M && min(idx,[],'all')==1)
        theta=complex(r.theta(:,1),r.theta(:,2));
    end
    assert(r.slots==U)
    phi=complex(r.phi(:,1),r.phi(:,2));
    assert(numel(phi)==M && numel(theta)==N && max(abs(abs([theta;phi])-1))<1e-10)
    table=zeros(U);
    P=zeros(k,U);
    for u=1:U
        v=phi;
        if N>0,v(idx(u,:))=v(idx(u,:)).*theta;end
        P(:,u)=.01*abs(A*v).^2;
        for b=1:U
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
    err(2)=max(err(2),abs(max(table(:))-r.score));
    err(3)=max(err(3),abs(min(max(P,[],2))-r.score));
    ix=sub2ind(size(P),(1:k)',r.assign(:)+1);
    err(4)=max(err(4),max(abs(P(ix)-r.score)));
    pairs=pairs+numel(table);
    values=values+numel(P);
end
assert(max(err)<1e-8)
report=struct('cases',numel(rows),'ordered_pairs',pairs,'fields',values,'errors',err);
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
