function out=check_menu()
%CHECK_MENU Verify every common group rate and cyclic switching bound.
here=fileparts(mfilename('fullpath'));
d=fullfile(here,'switches');
old=path;clean=onCleanup(@()path(old));
addpath(fileparts(here),'-begin')
[H,G,B,~,cfg,L]=channel_bank('physical-4b',6,0:999);
assert(cfg.ratio==100 && cfg.watts==100 && cfg.U==6)
menu=jsondecode(fileread(fullfile(d,'menu.json')));
prices=jsondecode(fileread(fullfile(d,'times.json')));
plans=jsondecode(fileread(fullfile(here,'schedules.json')));
tab=readtable(fullfile(d,'configs.csv'));
cost=readtable(fullfile(d,'costs.csv'));
assert(numel(menu)==9 && numel(prices)==511 && height(tab)==9 && height(cost)==101)
lo=zeros(9,63);hi=lo;
groups=zeros(63,6);gap=0;err=zeros(1,6);margin=inf;count=0;
M=L.mean(17:end,:);tau=10^.3;
beams=cell(9,63);
for i=1:9
    e=one(menu,i);
    j=[2 5 8 9 9 9 9 9 9];
    p=one(plans,j(i));a=one(p.slots,max(1,i-3));
    assert(max(abs(a.phase(:)-e.angle(:)))<1e-12)
    phase=exp(1i*e.angle(:).');
    F=L.mean(1:16,:);
    F(11:end,:)=F(11:end,:)+(L.ground.*phase)*M;
    D=L.variance(1:16,:);
    D(11:end,:)=D(11:end,:)+(abs(L.ground).^2+L.diffuse)*L.variance(17:end,:);
    C=zeros(16,16,16);
    for j=1:16
        C(:,:,j)=F(j,:)'*F(j,:)+diag(D(j,:));
        if j>10,C(:,:,j)=C(:,:,j)+L.diffuse*(M'*M);end
    end
    for g=1:63
        b=one(e.groups,g);assert(b.group==g);
        groups(g,:)=bitget(g,1:6);
        ix=[1:10,10+find(groups(g,:))];
        n=numel(ix);
        y=b.prices(:);p=b.p(:);
        assert(min(y)>0 && sum(y)>100 && min(p)>0 && abs(sum(p)-100)<1e-8)
        S=eye(16)+sum(C(:,:,ix).*reshape(p,1,1,[]),3);
        R=eye(16)+sum(C(:,:,ix).*reshape(y,1,1,[]),3);
        V=zeros(16,n);G0=zeros(n);
        targets=[tau*ones(10,1);b.target*ones(n-10,1)];
        for j=1:n
            Q=C(:,:,ix(j));
            [U,D0]=eig((Q+Q')/2,(S+S')/2,'chol');
            [~,k]=max(real(diag(D0)));
            V(:,j)=U(:,k)/norm(U(:,k));
            cap=tau;
            if j>10,cap=b.upper;end
            E=R-(1+1/cap)*y(j)*Q;
            margin=min(margin,min(real(eig((E+E')/2))));
        end
        for j=1:n
            G0(j,:)=real(sum(conj(V).*(C(:,:,ix(j))*V),1));
        end
        % Solve the physical, not the virtual, power equations.
        powers=(diag((1+1./targets).*diag(G0))-G0)\ones(n,1);
        assert(min(powers)>0)
        W=V.*sqrt(powers.');
        A=G0.*powers.';
        received=diag(A)./(1+sum(A-diag(diag(A)),2));
        err(1)=max(err(1),abs(sum(powers)-100));
        err(2)=max(err(2),max(abs(received-targets)));
        assert(min(received(1:10))>tau-1e-8 && b.upper>max(received(11:end)))
        lo(i,g)=log2(1+min(received(11:end)));hi(i,g)=log2(1+b.upper);
        gap=max(gap,hi(i,g)-lo(i,g));count=count+1;
        X=zeros(16);X(:,ix)=W;
        beams{i,g}=X;
    end
end
assert(count==567 && margin>0 && gap<1e-6)
a=zeros(511,1);b=a;r=a;
factor=0;singles=2.^(0:5);mixed=sum(groups,2)>1;
for j=1:511
    v=one(prices,j);assert(v.mask==j);
    selected=find(bitget(j,1:9));r(j)=numel(selected);
    assert(r(j)==v.limit)
    weight=v.dual(:);assert(min(weight)>=0 && abs(sum(weight)-1)<1e-10)
    t=zeros(1,6);u=0;used=[];
    for k=1:numel(v.slots)
        s=one(v.slots,k);i=s.phase+1;g=s.group;
        assert(ismember(i,selected) && s.duration>0);
        used(end+1)=i; %#ok<AGROW>
        t=t+s.duration*lo(i,g)*groups(g,:);u=u+s.duration;
    end
    assert(abs(u-1)<1e-10 && numel(unique(used))==v.used)
    a(j)=min(t);top=max(hi(selected,:),[],1);
    b(j)=max(top.*(groups*weight).');
    err(3)=max(err(3),max(abs([a(j)-v.lower,b(j)-v.upper])));
    % Can one replace any non-singleton equal-rate group by singletons
    % in less time, using only configurations in this same subset?
    need=1./max(lo(selected,singles),[],1);
    factor=max(factor,max(top(mixed).*(groups(mixed,:)*need.').'));
end
assert(factor<1 && all(a<=b) && max(b-a)<1e-6)
for k=1:9
    v=one(prices,tab.mask(k));
    assert(tab.limit(k)==k && v.limit<=k && tab.used(k)==v.used)
    ix=r<=k;
    err(4)=max(err(4),max(abs([max(a(ix))-tab.lower(k),max(b(ix))-tab.upper(k)])));
    physical=zeros(6,1000);
    for l=1:numel(v.slots)
        s=one(v.slots,l);
        e=one(menu,s.phase+1);W=beams{s.phase+1,s.group};
        A=H;
        A(11:end,:,:)=A(11:end,:,:)+pagemtimes(B.*exp(1i*e.angle(:).'),G);
        X=abs(pagemtimes(A,W)).^2;
        loc=(1:17:256)'+256*(0:999);
        sig=X(loc);X(loc)=0;
        sn=sig./(1+reshape(sum(X,2),16,1000));
        physical=physical+s.duration*log2(1+sn(11:end,:));
    end
    m=sum(physical,1);
    err(5)=max(err(5),max(abs([min(mean(physical,2))-tab.user_min(k), ...
        mean(m)-tab.sum_rate(k),std(m)/sqrt(1000)-tab.sum_se(k)])));
end
for j=1:101
    h=(j-1)/1000;w=cost.mask(j);v=one(prices,w);
    assert(v.used==cost.configurations(j) && abs(h-cost.dead_time(j))<1e-12)
    duty=1-h*v.used*(v.used>1);
    ref=max(b.*(1-h*r.*(r>1)));
    err(6)=max(err(6),max(abs([duty-cost.retained(j), ...
         duty*a(w)-cost.lower(j),ref-cost.upper(j)])));
end
assert(max(err)<1e-7)
out=struct('groups',count,'subsets',numel(prices),'prices',height(cost), ...
    'max_group_gap',gap,'margin',margin,'mixed_factor',factor, ...
    'max_frame_gap',max(b-a),'errors',err);
end

function v=one(a,i)
if iscell(a),v=a{i};else,v=a(i);end
end
