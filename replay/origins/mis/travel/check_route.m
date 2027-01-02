function report=check_route()
%CHECK_ROUTE Rebuild each field and verify budget optima by dense min-plus DP.
% The computation starts with aperture phases. It does not use Python's
% distance transform or its binary search on candidate values.
base=fullfile(fileparts(mfilename('fullpath')),'cases');
files=dir(fullfile(base,'*.json'));
assert(numel(files)==23)
counts=zeros(1,3);
bound=zeros(3,6);
values=zeros(1,2);
unique_rows=false(3,600);
n=0;
for i=1:numel(files)
    x=jsondecode(fileread(fullfile(base,files(i).name)));
    for j=1:numel(x)
        if iscell(x),z=x{j};else,z=x(j);end
        g=z.figure-8;
        assert(g>=1 && g<=3 && ~unique_rows(g,z.point+1))
        unique_rows(g,z.point+1)=true;
        counts(g)=counts(g)+1;
        m=z.m(:);s=z.n(:);stops=m-s+1;
        h=stops(1);w=stops(2);p=h*w;
        q=(0:p-1)';
        r=floor(q/w);c=mod(q,w);
        D=abs(r-r')+abs(c-c');
        assert(p>1 && z.trip==2*(h+w-2) && isequal(z.points(:)',[0 1 2 4 8 16]))
        phi=reshape(complex(z.phi(:,1),z.phi(:,2)),m(2),m(1)).';
        % jsondecode collapses a single [real,imag] row into a column.
        pts=reshape(z.theta,prod(s),2);
        theta=reshape(complex(pts(:,1),pts(:,2)),s(2),s(1)).';
        assert(max(abs(abs([phi(:);theta(:)])-1))<2e-7)
        a=linspace(-60,60,z.K)';
        [row,col]=ndgrid(0:m(1)-1,0:m(2)-1);
        G=exp(1i*pi*sind(45)*(sind(a)*row(:)'+cosd(a)*col(:)'));
        table=zeros(z.K,p);
        for l=1:p
            u=phi;
            ix=r(l)+(1:s(1));iy=c(l)+(1:s(2));
            u(ix,iy)=u(ix,iy).*theta;
            table(:,l)=.01*abs(G*u(:)).^2;
        end
        assert(abs(min(max(table,[],2))-z.free)<1e-8)
        values(1)=max(values(1),abs(min(max(table,[],2))-z.free));
        for b=1:6
            budget=z.trip*z.points(b);
            achieved=z.values(b);
            [actual,cost]=path(table,D,z.routes(b,:));
            assert(cost==z.costs(b) && cost<=budget)
            values(2)=max(values(2),abs(achieved-actual));
            assert(abs(actual-achieved)<1e-8)
            assert(shortest(table,D,achieved-1e-8)<=cost)
            assert(shortest(table,D,achieved+1e-8)>budget)
            bound(g,b)=bound(g,b)+(achieved>z.ceiling+1e-6);
            n=n+1;
        end
        need=[z.free-1e-8,.95*z.free,z.ceiling+1e-6];
        for b=1:3
            cost=z.goals(b);
            if cost<0
                assert(all(z.paths(b,:)==-1) && isinf(shortest(table,D,need(b)+1e-9)))
            else
                [actual,q]=path(table,D,z.paths(b,:));
                assert(actual>=need(b)-1e-9 && cost==q)
                assert(shortest(table,D,need(b)-1e-9)<=cost)
                assert(shortest(table,D,need(b)+1e-9)>=cost)
            end
        end
    end
end
assert(isequal(counts,[591 72 48]) && n==4266)
report=struct('cases',counts,'optima',n,'errors',values,'above',bound);
end

function d=shortest(t,D,goal)
cost=D(1,:);
cost(t(1,:)<goal)=inf;
for j=2:size(t,1)
    cost=min(D+cost',[],1);
    cost(t(j,:)<goal)=inf;
end
d=min(cost+D(1,:));
end

function [score,n]=path(t,D,p)
route=p+1;
assert(all(route==round(route) & route>0 & route<=size(t,2)))
score=min(t(sub2ind(size(t),1:size(t,1),route)));
n=sum(D(sub2ind(size(D),[1,route],[route,1])));
end
