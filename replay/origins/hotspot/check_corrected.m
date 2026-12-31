function out = check_corrected(folder)
% Independent MATLAB R2022b receiver model and paired Monte Carlo replay.
% Rebuild the spherical waves, then use common inputs to isolate arithmetic.
if nargin==0, folder=fileparts(mfilename('fullpath')); end
scenes=read_data(folder,'scenes.json');
los=read_data(folder,'steering.json');
gates=read_data(folder,'admission.json');
rebuilt=0;
for i=1:6
    s=item(scenes,i); c=item(los,i);
    assert(s.U==i)
    waves={s.pos_array,s.pos_user,'H';s.pos_array,s.pos_unit,'G';s.pos_unit,s.pos_user,'R'};
    for j=1:3
        a=waves{j,1};b=waves{j,2};
        D=sqrt(sum((reshape(a,[],1,3)-reshape(b,1,[],3)).^2,3));
        rebuilt=max(rebuilt,err(exp(1i*(2*pi/s.lambda_c)*D),cx(c.(waves{j,3}))));
    end
end
assert(rebuilt<1e-7)
maxerr=0; least=Inf; primal=0; dual=0;
for j=1:54
    t=item(gates.admission,j);
    if strcmp(t.profile,'historical'), goal=.5;
    elseif strcmp(t.profile,'common'), goal=gates.common;
    else, assert(strcmp(t.profile,'high')), goal=10^.3; end
    assert(abs(t.target-goal)<1e-14)
    [e,price]=admit(item(scenes,t.U),item(los,t.U),t.db,t.target,t,25);
    maxerr=max(maxerr,e);least=min(least,price);
    primal=primal+t.feasible;dual=dual+~t.feasible;
end
level=.5;
for j=1:18
    t=item(gates.probes,j);
    [e,~]=admit(item(scenes,t.U),item(los,t.U),t.db,t.low,t.primal,12.5);
    maxerr=max(maxerr,e);
    level=min(level,t.low);
    if ~isempty(t.high)
        assert(t.low<t.high && t.high-t.low<4e-6)
        [e,price]=admit(item(scenes,t.U),item(los,t.U),t.db,t.high,t.dual,12.5);
        least=min(least,price);maxerr=max(maxerr,e);
    else
        assert(t.low==.5)
    end
end
assert(primal==33 && dual==21 && least>0 && maxerr<1e-8 && level==gates.common)
methods={'NoRIS','TwoStage','AO','Aligned','Refined'};
mcmax=0;scoremax=0;feas=0;n=0;diffmax=0;seen=false(3,3,6);
profiles={'historical','common','high'};
for j=1:numel(profiles)
    name=profiles{j};
    for db=0:10:20
        if j==3 && db~=20, continue, end
        z=read_data(folder,sprintf('physical-%s-%d.json',name,db));
        for id=1:numel(z.rows)
            d=item(z.rows,id); t=item(z.states,id);
            u=d.U; s=item(scenes,u); c=item(los,u); k=16-u;
            gate=item(gates.admission,3*(db/10*6+u-1)+j);
            assert(gate.feasible && d.target==gate.target && d.U==gate.U && d.db==gate.db)
            assert(t.U==u && db==t.db && db==d.db && strcmp(t.profile,name) && strcmp(d.profile,name))
            assert(~seen(j,db/10+1,u) && d.draws==1000)
            seen(j,db/10+1,u)=true;
            b=10^(db/10); ground=100; if j==3, ground=1; end
            H=cx(c.H); G=cx(c.G); R=cx(c.R); m=s.mu_S_u(:); m0=s.mu_S_0;
            stream=RandStream('mt19937ar','Seed',3309957);
            D=sqrt(m/(1+b)).*(sqrt(b)*H'+normal(stream,16,16));
            A=sqrt(m0/(1+b))*(sqrt(b)*G'+normal(stream,25,16));
            B=(sqrt(ground)*R(:,k+1:end)'+normal(stream,u,25))/sqrt(1+ground);
            scores=struct;
            for h=1:numel(methods)
                tag=methods{h}; x=t.beams.(tag); ref=d.points.(tag);
                p=cx(x.p); W=cx(x.W);
                mg=.04*(h~=1);
                [r,e]=powers(H,G,R,p,W,b,ground,mg,m0,m,k,ref);
                scoremax=max(scoremax,e);
                feas=max([feas,d.target-min(r(1:k)),max(abs(abs(p)-1)),abs(sum(abs(W(:)).^2)-25)]);
                X=D;
                X(k+1:end,:,:)=X(k+1:end,:,:)+pagemtimes(B.*reshape(sqrt(mg)*p,1,25),A);
                V=abs(pagemtimes(X,W)).^2;
                ratios=zeros(16,d.draws);
                for a=1:16
                    ratios(a,:)=V(a,a,:)./(1+sum(V(a,[1:a-1 a+1:end],:),2));
                end
                per=log2(1+ratios(k+1:end,:)); total=sum(per,1);
                outage=ratios(1:k,:)<d.target;
                y=ref.mc;
                mcmax=max([mcmax,err(mean(per,2),y.per_user),abs(mean(total)-y.mean),...
                   abs(std(total)/sqrt(d.draws)-y.se),abs(total(1)-y.first),abs(total(end)-y.last),...
                   err(mean(outage,2),y.individual_outage),abs(mean(any(outage,1))-y.any_outage)]);
                scores.(tag)=total;
                n=n+1;
            end
            keys={'AO','NoRIS';'TwoStage','NoRIS';'Aligned','TwoStage';'Refined','AO';'Refined','NoRIS'};
            for pair=1:5
                L=keys{pair,1}; Q=keys{pair,2};
                y=d.paired.([L '_' Q]); delta=scores.(L)-scores.(Q);
                diffmax=max([diffmax,abs(mean(delta)-y.mean),abs(std(delta)/sqrt(d.draws)-y.se)]);
            end
        end
    end
end
assert(n==165 && nnz(seen)==33 && max([feas,mcmax,scoremax,diffmax])<1e-7)
out=struct('feasible',primal,'excluded',dual,'calibration',18,'rebuild',rebuilt,...
    'admission',maxerr,'min_eigenvalue',least,'states',n,'trials',n*1000,...
    'moments',scoremax,'feasibility',feas,'mc',mcmax,'paired',diffmax);
end

function [r,e]=powers(H,G,R,p,W,b,c,mg,m0,m,k,y)
r=zeros(16,1);
for a=1:16
    d=sqrt(m(a)*b/(1+b))*H(:,a);
    S=m(a)/(1+b)*eye(16);
    if a>k
        % Condition on the ground channel. Each satellite scatter term
        % contributes its ground link second moment to every diagonal.
        A=sqrt(m0*b/(1+b))*G*diag(conj(p));
        d=d+A*(sqrt(mg*c/(1+c))*R(:,a));
        S=S+A*A'*(mg/(1+c))+25*mg*m0/(1+b)*eye(16);
    end
    Z=W'*(S+d*d')*W;
    z=real(diag(Z));
    r(a)=z(a)/(1+sum(z([1:a-1 a+1:end])));
end
rate=log2(1+r(k+1:end));
e=max([err(r(1:k),y.protected),err(rate,y.users),abs(sum(rate)-y.moment)]);
end

function [e,price]=admit(s,c,db,goal,t,P)
H=cx(c.H); b=10^(db/10);k=16-s.U;
C=zeros(16,16,k);
for i=1:k
    C(:,:,i)=(eye(16)+b*(H(:,i)*H(:,i)'))*s.mu_S_u(i)/(1+b);
end
if t.feasible, p=t.powers(:); else, p=t.prices(:); end
assert(numel(p)==k && min(p)>=0)
S=eye(16)+sum(C.*reshape(p,1,1,k),3); S=(S+S')/2;
price=Inf;
if t.feasible
    V=zeros(16,k);
    for i=1:k
        [U,D]=eig(C(:,:,i),S,'chol');
        [~,id]=max(real(diag(D))); v=U(:,id);
        V(:,i)=v/norm(v);
    end
    W=V.*sqrt(t.downlink(:)).';
    e=max(abs(sum(p)-t.required),abs(sum(abs(W(:)).^2)-t.required));
    for i=1:k
        a=real(diag(W'*C(:,:,i)*W));
        e=max(e,abs(a(i)/(1+sum(a([1:i-1 i+1:end])))-goal));
    end
    assert(t.required<P && all(t.downlink>=0))
else
    for i=1:k
        Z=S-(1+1/goal)*p(i)*C(:,:,i);
        price=min(price,min(eig((Z+Z')/2)));
    end
    e=max(abs(price-t.psd),abs(sum(p)-t.lower));
    assert(price>0 && sum(p)>P)
end
end

function q=normal(stream,r,c)
u=rand(stream,r,c,1000);v=rand(stream,r,c,1000);
q=sqrt(-log(u)).*exp(2i*pi*v);
end

function a=cx(b)
a=complex(b.real,b.imag);
end

function v=err(a,b)
assert(numel(a)==numel(b))
v=max(abs(a(:)-b(:)));
end

function q=read_data(d,f)
q=jsondecode(fileread(fullfile(d,f)));
end

function a=item(y,j)
if iscell(y), a=y{j}; else, a=y(j); end
end
