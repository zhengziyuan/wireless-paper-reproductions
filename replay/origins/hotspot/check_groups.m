function out=check_groups(folder)
% Check every resource block, beam and fading draw in the grouped experiment.
if nargin==0, folder=fileparts(mfilename('fullpath')); end
s=jsondecode(fileread(fullfile(folder,'scenes.json')));
waves=jsondecode(fileread(fullfile(folder,'steering.json')));
plans=jsondecode(fileread(fullfile(folder,'group-admission.json')));
cnt=0;path=0;frames=0; err=0; min_dual=Inf; feasibility=0;
for one=0:17
    f=fullfile(folder,'slots',sprintf('case-%02d.json',one));
    t=jsondecode(fileread(f));u=t.U;k=16-u;
    d=item(plans,one+1);assert(d.U==u && d.db==t.db)
    b=10^(t.db/10); L=waves(u);
    h=cx(L.H);g=cx(L.G);r=cx(L.R);
    m=s(u).mu_S_u(:);m0=s(u).mu_S_0;
    K=numel(d.parts);assert(t.groups==K && t.slots==K*u)
    assert(all(abs(t.duty-1/K)<1e-14) && t.draws==1000)
    used=[];
    for a=1:K
        part=item(d.parts,a); ids=part.users(:)+1;
        assert(all(ids>0 & ids<=k));used=[used;ids]; %#ok<AGROW>
    end
    assert(isequal(sort(used),(1:k)'))
    stream=RandStream('mt19937ar','Seed',3309957);
    direct=sqrt(m/(1+b)).*(sqrt(b)*h'+noise(stream,16,16));
    surface=sqrt(m0/(1+b))*(sqrt(b)*g'+noise(stream,25,16));
    scatter=noise(stream,6,25);
    ground=(r(:,k+1:end)'+scatter(1:u,:,:))/sqrt(2);
    for name={'direct','alignment','optim'}
        label=name{1};res=t.methods.(label);
        per=zeros(16,1000);scores=zeros(K*u,1);
        scale=.04*(~strcmp(label,'direct'));
        assert(numel(res.points)==t.slots)
        for j=1:t.slots
            z=item(res.points,j);
            assert(z.group==floor((j-1)/u) && z.user==mod(j-1,u))
            a=item(d.parts,z.group+1);
            i=k+1+z.user;idx=[a.users(:)+1;i];n=numel(idx);
            W=cx(z.beam); p=exp(1i*z.angles(:)); C=complex(zeros(16,16,n));
            for l=1:n-1
                col=h(:,idx(l));
                C(:,:,l)=m(idx(l))/(1+b)*(eye(16)+b*(col*col'));
            end
            v=sqrt(b/(1+b))*(sqrt(m(i))*h(:,i)+sqrt(m0*scale/2)*(g*diag(conj(p))*r(:,i)));
            C(:,:,n)=v*v'+eye(16)*(m(i)+25*m0*scale)/(1+b)+b*m0*scale/(2+2*b)*(g*g');
            ratio=zeros(n,1);
            for l=1:n
                w=real(diag(W'*C(:,:,l)*W));
                ratio(l)=w(l)/(1+sum(w([1:l-1 l+1:end])));
            end
            scores(j)=log2(1+ratio(n));
            prices=z.certificate.price(:);
            B=eye(16)+sum(reshape(prices,1,1,n).*C,3);
            for l=1:n
                Y=B-(1+1/ratio(l))*prices(l)*C(:,:,l);
                min_dual=min(min_dual,min(eig((Y+Y')/2)));
            end
            assert(min(prices)>0)
            feasibility=max([feasibility,max(abs(ratio(1:n-1)-10^.3)),abs(norm(W,'fro')^2-25), ...
                     abs(sum(prices)-25),max(abs(abs(p)-1))]);
            H=direct(idx,:,:);
            H(n,:,:)=H(n,:,:)+sqrt(scale)*pagemtimes(ground(z.user+1,:,:).*p.',surface);
            channels=abs(pagemtimes(H,W)).^2;
            rates=zeros(n,1000);count=zeros(n-1,1);
            for l=1:n
                rr=channels(l,l,:)./(1+sum(channels(l,[1:l-1 l+1:end],:),2));
                rates(l,:)=log2(1+rr);
                if l<n, count(l)=sum(rr<10^.3)/1000;end
            end
            per(idx,:)=per(idx,:)+rates/t.slots;
            err=max([err,max(abs(mean(rates,2)-z.mc(:))),max(abs(ratio-z.ratios(:))), ...
                  abs(scores(j)-z.rate),max(abs(count-z.outage(:)))]);
            cnt=cnt+1;path=path+1000;
        end
        y=sum(per(k+1:end,:),1);
        err=max([err,max(abs(mean(per,2)-res.per_user(:))),abs(mean(scores)-res.moment), ...
               abs(mean(y)-res.mean),abs(std(y)/sqrt(1000)-res.SE)]);
        frames=frames+numel(y);
    end
end
assert(err<1e-8 && min_dual> -1e-7 && feasibility<1e-8 && frames==54000)
out=struct('beams',cnt,'slot_draws',path,'frame_totals',frames,'error',err,'feasibility',feasibility,'min_dual',min_dual);
end

function x=noise(stream,n,m)
u=rand(stream,n,m,1000);v=rand(stream,n,m,1000);
x=sqrt(-log(u)).*exp(2i*pi*v);
end

function t=item(q,i)
if iscell(q), t=q{i}; else, t=q(i); end
end

function a=cx(q)
a=complex(q.real,q.imag);
end
