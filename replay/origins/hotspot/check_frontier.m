function out=check_frontier(folder)
% Recompute individual noisy ratios and PSD bounds from steering vectors.
if nargin==0, folder=fileparts(mfilename('fullpath')); end
s=jsondecode(fileread(fullfile(folder,'scenes.json')));
waves=jsondecode(fileread(fullfile(folder,'steering.json')));
cnt=0; a=Inf; d=Inf; err=0; yes=zeros(3,5); half=yes;
for z=1:3
    db=(z-1)*10;b=10^(db/10);
    data=jsondecode(fileread(fullfile(folder,sprintf('protection-bounds-%d.json',db))));
    assert(numel(data)==6)
    for u=1:6
        q=item(data,u);assert(q.db==db && q.U==u && numel(q.limits)==5)
        k=16-u;h=waves(u).H;H=complex(h.real,h.imag);m=s(u).mu_S_u(:);
        C=zeros(16,16,k);
        for i=1:k
            C(:,:,i)=m(i)/(b+1)*(eye(16)+b*H(:,i)*H(:,i)');
        end
        prev=0;
        for j=1:5
            y=item(q.limits,j);
            if j==5
                assert(isempty(y.watts)||isnan(y.watts))
                noise=0;
            else
                assert(y.watts==12.5*2^(j-1))
                noise=1/y.watts;
            end
            assert(y.upper>y.lower && y.upper-y.lower<1e-7 && y.lower>prev)
            prev=y.upper;
            V=complex(y.V.real,y.V.imag);
            p=y.prices(:);w=y.shares(:);
            assert(numel(w)==k && numel(p)==k && all(p>0 & w>0))
            assert(abs(sum(w)-1)<2e-12 && abs(sum(p)-1)<2e-12)
            assert(max(abs(vecnorm(V)-1))<1e-12)
            T=noise*eye(16); Q=V.*sqrt(w.');
            for i=1:k
                T=T+p(i)*C(:,:,i);
                sig=real(Q(:,i)'*C(:,:,i)*Q(:,i));
                f=Q(:,[1:i-1 i+1:k]);
                den=noise+real(trace(f'*C(:,:,i)*f));
                a=min(a,sig/den-y.lower);
                assert(sig/den<y.upper)
            end
            ps=Inf;
            for i=1:k
                R=T*(y.upper/(1+y.upper))-p(i)*C(:,:,i);
                ps=min(ps,min(eig((R+R')/2)));
            end
            d=min(d,ps);err=max(err,abs(ps-y.minimum_slack));
            yes(z,j)=yes(z,j)+(y.lower>=10^.3);
            half(z,j)=half(z,j)+(y.lower>=.5);
            cnt=cnt+1;
        end
    end
end
assert(cnt==90 && a>0 && d>0 && err<1e-9)
out=struct('intervals',cnt,'primal',a,'dual',d,'gap',err,'high',yes,'low',half);
end
function r=item(a,i)
if iscell(a),r=a{i};else,r=a(i);end
end
