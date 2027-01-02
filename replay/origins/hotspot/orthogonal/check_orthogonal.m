function report=check_orthogonal(folder)
%CHECK_ORTHOGONAL Independent MATLAB checks of statistical phase metrics.
% Rebuild the protected null spaces by full SVD, recompute statistical
% beam powers, and compare all 1,000 validation channels per design.
if nargin<1,folder=fileparts(mfilename('fullpath'));end
parent=fileparts(folder);
addpath(parent,'-begin')
metric_names={'legacy','orthogonal','balanced','whitened'};
panels={'physical-0db','physical-4a','physical-4b'};
states=0;trials=0;passed=0;trained=0;amplified=0;
err=zeros(1,11);small=inf;
for idx=0:18
    file=sprintf('case-%02d.json',idx);
    row=jsondecode(fileread(fullfile(folder,file)));
    ref=sprintf('field-%02d.json',idx);
    old=jsondecode(fileread(fullfile(parent,'common-fields',ref)));
    d=row.db;u=row.U;k=16-u;
    assert(row.index==idx && old.db==d && old.U==u && old.target==row.target)
    assert(strcmp(row.profile,old.profile) && row.starts==50 && old.starts==50)
    gates=jsondecode(fileread(fullfile(parent,sprintf('common-limit-%d.json',d))));
    admission=item(gates,u);
    gate=admission.profiles.(row.profile);
    assert(gate.feasible && abs(gate.target-old.target)<1e-12)
    [H,G,B,~,cfg,L]=channel_bank(panels{d/10+1},u,0:999);
    assert(cfg.watts==100 && cfg.ratio==10^(d/10))
    C=zeros(16,16,k);
    for i=1:k
        a=L.mean(i,:);
        C(:,:,i)=a'*a+diag(L.variance(i,:));
    end
    % The common and original-target profiles at 20 dB use the same
    % protected channels. Only the protected-only prices can change.
    if idx<18
        legacy=quadrature(L,k);
        [projector,count,training_error]=basis(L,k,d,u);
        trained=trained+8192;
        amplified=amplified+count;
    else
        assert(d==20 && u==6 && strcmp(row.profile,'requested'))
    end
    assert(row.diagnostics.training.amplified==count)
    assert(row.diagnostics.training.draws==8192 && training_error<1e-10)
    R=eye(16)+sum(C.*reshape(gate.powers,1,1,[]),3);
    expected={legacy,projector,projector*real(trace(legacy))/u,R\eye(16)};
    for t=1:numel(metric_names)
        name=metric_names{t};
        m=expected{t};
        saved=matrix(row.metrics.(name));
        assert(max(abs(m-m'),[],'all')<1e-10 && min(eig((m+m')/2))>-1e-10)
        metric_error=max(abs(m-saved),[],'all');
        if t==1,z=old.designs.TwoStage;else,z=row.designs.(name);end
        W=matrix(z.W);
        phase=matrix(z.phase);
        [stat,Cfull]=moments(L,k,C,phase,W);
        obj=sum(log2(1+stat(k+1:16)));
        small=min(small,min(stat(1:k))-row.target);
        assert(min(stat(1:k))>=row.target-1e-8)
        stored=zeros(50,1);
        for j=1:50
            a=item(z.trials,j);
            assert(a.seed==j-1 && a.protection_margin>=-1e-8 && a.power_error<1e-7)
            stored(j)=a.score;
            assert(a.stopped==(a.active_gap<=1e-5 && a.phase_norm<=1e-6))
            passed=passed+double(a.stopped);
        end
        [best,winner]=max(stored);
        assert(winner==z.index+1 && abs(best-z.score)<1e-10)
        V=H;
        V(k+1:16,:,:)=V(k+1:16,:,:)+pagemtimes(B.*phase(:).',G);
        power=abs(pagemtimes(V,W)).^2;
        take=(1:17:256)'+256*(0:999);
        receive=power(take);
        power(take)=0;
        sinr=receive./(1+reshape(sum(power,2),16,1000));
        rate=log2(1+sinr);
        total=sum(rate(k+1:end,:),1);
        prob=mean(sinr(1:k,:)<row.target,2);
        objective_error=0;gradient_error=0;
        if t>1
            [objective_error,gradient_error]=check_phase(L,k,m,phase,z,Cfull);
        end
        e=[metric_error max(abs(abs(phase)-1)) abs(sum(abs(W(:)).^2)-100)...
           max(abs(stat-z.sinr(:))) abs(obj-z.score) max(abs(total.'-z.mc.samples(:)))...
           max(abs(prob-z.mc.outage(:))) max(abs(mean(rate,2)-z.mc.users(:)))...
           abs(std(total)/sqrt(1000)-z.mc.se) objective_error gradient_error];
        assert(abs(mean(total)-z.mc.mean)<1e-8)
        assert(all(isfinite(e)) && max(e(1:10))<1e-7 && e(11)<1e-6)
        err=max(err,e);
        states=states+1;
        trials=trials+numel(total);
    end
end
assert(states==76 && trials==76000 && trained==147456)
report=struct('states',states,'checks',trials,'training_channels',trained,...
    'amplified',amplified,'accepted_stops',passed,'starts',50*states,...
    'errors',err,'minimum_margin',small);
end


function v=matrix(z)
v=complex(z.real,z.imag);
end


function r=item(rows,i)
if iscell(rows),r=rows{i};else,r=rows(i);end
end

function M=quadrature(L,k)
% Independent Gauss-Legendre construction from the Jacobi matrix.
n=120;
j=1:n-1;
d=j./sqrt(4*j.^2-1);
[vec,D]=eig(diag(d,1)+diag(d,-1));
x=diag(D);
t=(1+x)./(1-x);
w=4*vec(1,:).'.^2./(1-x).^2;
meanA=eye(16);
correction=zeros(16);
for i=1:k
    mu=L.mean(i,:);s=L.variance(i,:);
    total=sum(abs(mu).^2+s);
    u=t/total;
    q=1+u*s;
    shifted=mu./q;
    variance=s./q;
    a=exp(-sum(log(q),2)-u.*sum(abs(mu).^2./q,2)).*w/total;
    T=shifted'*(shifted.*a)+diag(a.'*variance);
    assert(abs(trace(T)-1)<1e-9)
    meanA=meanA-T;
    correction=correction+T-T*T;
end
M=meanA*meanA+correction;
end


function [P,count,error]=basis(L,k,d,u)
gen=RandStream('mt19937ar','Seed',7403201+100*d+u);
P=zeros(16);
count=0;
error=0;
for batch=1:16
    a=rand(gen,k,16,512);
    b=rand(gen,k,16,512);
    H=L.mean(1:k,:)+sqrt(L.variance(1:k,:)).*sqrt(-log(a)).*exp(2i*pi*b);
    for j=1:512
        h=H(:,:,j);
        [~,D,V]=svd(h);
        assert(D(k,k)>1e-12*D(1,1))
        null=V(:,k+1:16);
        P=P+null*null';
        error=max(error,norm(h*null,'fro')/norm(h,'fro'));
        A=h./vecnorm(h,2,2);
        count=count+double(norm(A)^2>2);
    end
end
P=P/8192;
assert(abs(trace(P)-u)<1e-10)
end


function [stat,C]=moments(L,k,base,p,W)
C=base;
G=L.mean(17:end,:);
for j=k+1:16
    a=L.ground(j-k,:).*p(:).';
    mean=L.mean(j,:)+a*G;
    diagonal=L.variance(j,:)+(abs(a).^2+L.diffuse)*L.variance(17:end,:);
    C(:,:,j)=mean'*mean+diag(diagonal)+L.diffuse*(G'*G);
end
stat=zeros(16,1);
for i=1:16
    powers=real(diag(W'*C(:,:,i)*W));
    desired=powers(i);
    powers(i)=0;
    stat(i)=desired/(1+sum(powers));
end
end


function [err,graderr]=check_phase(L,k,m,p,z,Cfull)
[value,C]=surrogate(L,k,m,p);
assert(max(abs(C-Cfull(:,:,k+1:16)),[],'all')<1e-9)
err=abs(value-z.surrogate.after)/z.surrogate.scale;
% Angular coordinate finite differences are independent of the analytic
% derivative used for the shared optimizer.
h=2e-5;
g=zeros(25,1);
for j=1:25
    left=p;right=p;
    left(j)=p(j)*exp(-1i*h);
    right(j)=p(j)*exp(1i*h);
    g(j)=(surrogate(L,k,m,right)-surrogate(L,k,m,left))/(2*h);
end
graderr=abs(norm(g)-z.surrogate.raw_norm)/z.surrogate.scale;
end


function [value,C]=surrogate(L,k,metric,p)
u=16-k;
G=L.mean(17:end,:);
V=L.variance(17:end,:);
D=diag(sum(V,2));
value=0;
C=zeros(16,16,u);
X=zeros(25,16,u);
Y=zeros(25,25,u);
for i=1:u
    r=L.ground(i,:).*p(:).';
    h=L.mean(k+i,:)+r*G;
    X(:,:,i)=r'*h+L.diffuse*G;
    Y(:,:,i)=r'*r+L.diffuse*eye(25);
    noise=L.variance(k+i,:)+(abs(r).^2+L.diffuse)*V;
    C(:,:,i)=h'*h+diag(noise)+L.diffuse*(G'*G);
    value=value+real(trace(metric*C(:,:,i)));
    for j=1:i-1
        value=value-real(trace(C(:,:,i)*C(:,:,j)))...
            -2*real(trace(X(:,:,i)'*D*X(:,:,j)))...
            -real(trace(Y(:,:,i)'*D*Y(:,:,j)*D));
    end
end
end
