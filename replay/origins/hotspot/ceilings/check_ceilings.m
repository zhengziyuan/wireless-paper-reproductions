function result = check_ceilings(cases, exchange)
%CHECK_CEILINGS Verify price, determinant and common-phase certificates.
% Example: check_ceilings([0 11],'proofs') after exporting those two cases.
% The MAT files contain proposals. Reconstruct the links from coordinates,
% test the matrix inequalities, and calculate the actual bounds here.

if nargin<1,cases=0:34;end
if nargin<2,exchange='proofs';end
assert(~isempty(cases) && all(ismember(cases,0:34)))
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
addpath(root,'-begin')
if ~iscell(exchange),exchange=repmat({exchange},1,numel(cases));end
assert(numel(exchange)==numel(cases))
out=cell(1,numel(cases));
for i=1:numel(cases)
    id=cases(i);
    path=fullfile(exchange{i},sprintf('proof-%02d.mat',id));
    q=load(path);
    original=jsondecode(fileread(fullfile(root,'transferred',sprintf('case-%02d.json',id))));
    tab=readmatrix(fullfile(folder,sprintf('draws-%02d.csv',id)),'NumHeaderLines',1);
    out{i}=audit_one(id,q,original,tab);
end
result=struct('cases',cases,'rows',{out});
end


function r = audit_one(index,q,v,rows)
budget=100+2e-7;
gate=10^.3-2e-8;
pad=2e-7;
u=v.description.users;k=16-u;
n=size(q.caps,1);
assert(n==1000 && numel(v.raw.Direct)==n && size(rows,1)==n)
assert(isequal(rows(:,1),(0:n-1)'))
[H,G,B,t,cfg]=channel_bank(['physical-' v.panel],v.index,0:n-1);
assert(cfg.watts==100 && abs(cfg.threshold-10^.3)<1e-12 && cfg.U==u)
assert(v.admission.admitted==n && isempty(v.admission.excluded))
cap=zeros(n,3);
floor_rate=zeros(n,3);
diag_count=0;
clearance=inf;
safety=inf;
for d=1:n
    g=H(1:k,:,d);
    h=H(k+1:16,:,d);
    ground=B(:,:,d);
    feed=G(:,:,d);
    random=h+ground*(exp(1i*t(:,d)).*feed);
    p=q.protected(d,:).';
    S=eye(16)+g'*(p.*g);
    b=budget-sum(p);
    assert(b>0 && all(p>0))
    local_cone=protected_test(S,g,p,gate);
    assert(abs(b-rows(d,2))<1e-7)
    R=chol((S+S')/2);
    if u==1
        ph=q.phase(d,:).';
        assert(max(abs(abs(ph)-1))<1e-10)
        chosen=h+ground*(ph.*feed);
        [floor_rate(d,1),cap(d,1),x1]=single_check(g,h,q.direct(d,:).',gate,pad);
        [floor_rate(d,2),cap(d,2),x2]=single_check(g,random,q.random(d,:).',gate,pad);
        [floor_rate(d,3),fixed_hi,x3]=single_check(g,chosen,q.qphase(d,:).',gate,pad);
        assert(abs(fixed_hi-floor_rate(d,3)-rows(d,10))<2e-7)
        local_cone=min([local_cone x1 x2 x3]);
        A=[h;ground.'.*feed]/R;
        V=g/R;
        mass=sum(abs(V).^2,2);
        hd=q.hdelta(d,:).';
        assert(all(hd>0))
        raw=diag(hd)-A*A';
        chol((raw+raw')/2);
        safety=min(safety,min(real(eig((raw+raw')/2))));
        target=q.split(d);
        assert(target>0)
        rho=target/(1+target);
        c=target/sum(hd);
        x=q.touch(d,:).';
        assert(min(x)>=0 && max(x)<=1)
        % Reconstruct each tangency from function values and derivatives.
        tau=p.*mass;
        a=1-tau;
        uden=1-rho*x;
        vden=a+tau*rho.*x;
        assert(min([a;uden;vden])>0)
        power_term=p./a.*(1./uden-1);
        loss_term=tau*rho.*x.^2./vden;
        dp=p./a*rho./uden.^2;
        dl=tau*rho.*(2*x./vden-tau*rho.*x.^2./vden.^2);
        price=dp+c*dl;
        intercept=b-sum(power_term+c*loss_term-price.*x);
        T=intercept*eye(16)-V'*((price./mass).*V);
        Q=A*T*A';
        delta=q.delta(d,:).';
        tangent=log2(1+max(target,sum(delta)))+pad;
        % Independent block test for the coupled price inequality.
        Y=V'.*sqrt(p.');
        gram=Y'*Y;
        cost=q.multiplier(d,:).';
        scale=q.quadratic(d);
        other=q.coupled(d,:).';
        coeff=(real(diag(gram)).*cost-abs(gram).^2*cost)./p;
        assert(all(cost>0) && all(coeff>0) && scale>0)
        weight=b+sum(p.*(sqrt(coeff)-1).^2);
        capacity=max(b-c,b*1e-6);
        C=gram+diag(p/capacity);
        L=rho*Y*diag(cost)*Y';
        top=diag(other)-A*(weight*eye(16)-L)*A';
        cross=A*(L*Y+(scale-weight)/2*Y);
        bottom=Y'*L*Y+scale*C;
        entire=[top -cross;-cross' bottom];
        combined=(entire+entire')/2;
        chol(combined);
        safety=min(safety,min(real(eig(combined))));
        feedback=log2(1+max(target,sum(other)))+pad;
        assert(max(abs(rows(d,11:12)-[tangent feedback]))<2e-7)
        cap(d,3)=min(tangent,feedback);
        assert(max(abs(floor_rate(d,:)-q.floors(d,:)))<2e-7)
        assert(max(abs(floor_rate(d,:)-rows(d,[5 7 9])))<2e-7)
        assert(all(floor_rate(d,:)<cap(d,:)))
    else
        cap(d,1)=fixed_check(h/R,b,q.direct(d,:).')+pad;
        cap(d,2)=fixed_check(random/R,b,q.random(d,:).')+pad;
        X=reshape(q.L(d,:,:),16,u-1);
        T=eye(16)-X*X';
        e=eig((T+T')/2);
        assert(min(e)>0 && max(e)<1+1e-9)
        split=-sum(log(e));
        w=q.weights(d,:).';
        assert(all(w>0))
        Q=zeros(26);
        for j=1:u
            A=[h(j,:);ground(j,:).'.*feed]/R;
            Q=Q+w(j)*(A*T*A');
        end
        delta=q.delta(d,:).';
        cap(d,3)=(split+envelope(b*sum(delta)./w,q.slope(d)))/log(2)+pad;
    end
    assert(abs(local_cone-rows(d,3))<1e-8 && rows(d,3)>0)
    clearance=min(clearance,local_cone);
    assert((u==1 || all(delta>0)) && max(abs(Q-Q'),[],'all')<1e-8*max(1,norm(Q,'fro')))
    slack=diag(delta)-(Q+Q')/2;
    chol(slack);
    safety=min(safety,min(real(eig(slack))));
    diag_count=diag_count+1;
end
assert(diag_count==n && safety>0)
err=max(abs(cap-q.caps),[],'all');
assert(err<2e-7 && max(abs(cap-rows(:,[4 6 8])),[],'all')<2e-7)
names={'Direct','Random','Trust','AO20','Alternating','Joint','Normalized'};
all_gaps=zeros(n,numel(names));
for j=1:numel(names)
    observed=v.raw.(names{j});
    assert(numel(observed)==n && min(observed)>=0)
    all_gaps(:,j)=cap(:,min(j,3))-observed(:);
end
assert(min(all_gaps,[],'all')>0)
assert(min(cap(:,3)-v.raw.Random(:))>0)
assert(max(abs(all_gaps-rows(:,end-7:end-1)),[],'all')<2e-7)
assert(max(abs(min(all_gaps(:,3:end),[],2)-rows(:,end)))<2e-7)
r=struct('index',index,'draws',n,'comparisons',numel(all_gaps),...
    'margin',min(all_gaps,[],'all'),'error',err,'cone',clearance,...
    'diagonal',safety,'primal',3*n*(u==1),'caps',mean(cap,1));
end


function c = protected_test(S,g,p,gate)
assert(all(p>0))
R=chol((S+S')/2);
mass=sum(abs(g/R).^2,2);
c=min(1-(1+1/gate)*p.*mass);
assert(c>1e-9)
% Also check the unreduced matrix cone for every protected beam.
for i=1:numel(p)
    row=g(i,:);
    D=S-(1+1/gate)*p(i)*(row'*row);
    chol((D+D')/2);
end
end


function [lo,hi,c] = single_check(g,h,v,gate,pad)
a=100+5e-7-sum(v);
assert(a>0 && a+sum(v)>100+2e-7)
S=eye(16)+g'*(v.*g);
T=S+a*(h'*h);
c=protected_test(T,g,v,gate);
hpower=real(h*(S\h'));
hi=log2(1+a*hpower)+pad;
% The unpadded hot-stream cone is singular by construction. Test it
% with the strictly larger SINR associated with the displayed bound.
M=T-a*(1+1/(2^hi-1))*(h'*h);
chol((M+M')/2);
% Independent physical feasibility test. Solve for all protected powers
% in terms of the remaining hot power, then exhaust the smaller budget.
C=[g;h];
V=T\C';
V=V./vecnorm(V);
J=abs(C*V).^2;
wanted=diag(J);
J(1:17:end)=0;
goal=10^.3+2e-8;
L=diag(wanted(1:15)/goal)-J(1:15,1:15);
pair=L\[ones(15,1) J(1:15,16)];
last=(100-3e-7-sum(pair(:,1)))/(1+sum(pair(:,2)));
p=[pair*[1;last];last];
assert(min(p)>0)
W=V.*sqrt(p.');
power=abs(C*W).^2;
signal=diag(power);
power(1:17:end)=0;
sinr=signal./(1+sum(power,2));
assert(sum(abs(W).^2,'all')<100 && min(sinr(1:15))>10^.3)
lo=log2(1+sinr(16));
assert(lo<hi && hi-lo<1e-4)
end


function rate = fixed_check(C,b,p)
assert(min(p)>=0)
K=eye(16)+C'*(p.*C);
R=chol((K+K')/2);
lever=sum(abs(C/R).^2,2);
invR=R\eye(16);
rate=(2*sum(log(real(diag(R))))+norm(invR,'fro')^2-16+b*max(lever))/log(2);
end


function y = envelope(a,t)
% Evaluate the affine upper envelope, including endpoints and all
% interior critical points of each one-dimensional function.
assert(t>0 && all(a>0))
root=sqrt(max(0,1-t^2./a));
z=[zeros(size(a)),ones(size(a)),(1-root)/t,(1+root)/t];
z(:,3:4)=z(:,3:4).*(a>=t^2);
z=min(max(z,0),1);
y=t+sum(max(log(1+a.*z.^2)-t*z,[],2));
end

