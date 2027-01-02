function result=check_restart(n,exchange)
%CHECK_RESTART Independently audit all locations, gradients and fast returns.
% check_restart(6) uses only repository JSON and the 10 original draws.
% After python -B restart_rates.py --export checks, check_restart(6,'checks')
% adds the common 1,000 fresh draws, including individual rate comparisons.
if nargin<1,n=4;end
assert(ismember(n,[4 6]))
full=nargin>1 && ~isempty(exchange);
if full && ~iscell(exchange),exchange={exchange,exchange};end
home=fileparts(mfilename('fullpath'));
source=fileparts(home);
base=fullfile(source,'inputs');
geometry=read_data(base,'geometry');
first=read_data(base,'fields-00');
second=read_data(base,'fields-25');
assert(first.first==0 && second.first==25)
raw=cat(1,complex(first.real,first.imag),complex(second.real,second.imag));
assert(isequal(size(raw),[50 10 8 7]))
m=n-1;
count=10+1000*full;
z=complex(zeros(50,count,n,m));
z(:,1:10,:,:)=raw(:,:,1:n,1:m);
if full
    for a=0:10:40
        bank=load(fullfile(exchange{1},sprintf('fresh-%02d.mat',a)));
        assert(bank.first==a && isequal(size(bank.fields),[10 1000 6 5]))
        z(a+1:a+10,11:end,:,:)=bank.fields(:,:,1:n,1:m);
    end
end
assert(all(isfinite(z),'all'))
endpoints={'compact','wide','blind1','blind2','blind3','blind4',...
    'sample1','sample2','sample3','sample4','coarse1','coarse2','coarse3','coarse4',...
    'grid','polish'};
methods={'base','blind','screen1','screen4','coarse1','coarse4','mixed','dense','polished'};
pools={1:2,1:6,[1 2 7],[1 2 7:10],[1 2 11],[1 2 11:14],[1 2 7:14],15,16};
prior=read_data(fullfile(source,'grid'),sprintf('n%d',n));
coarse=read_data(fullfile(source,'fullgrid'),sprintf('sets-%d-04',n));
d=18-3*(n-4);
dense=read_data(fullfile(source,'fullgrid'),sprintf('sets-%d-%02d',n,d));
result=struct('n',n,'layouts',50,'draws',count,'full',full);
for entry={'MRT','ZF'}
    mode=entry{1};
    label=sprintf('%d-%s',n,lower(mode));
    log=read_data(home,['scores-' label]);
    assert(log.n==n && strcmp(log.mode,mode) && isequal(log.endpoints(:),endpoints(:)))
    if full
        witness=load(fullfile(exchange{2},['witness-' label '.mat']));
    end
    v=struct('checked',0,'certified',0,'evaluated',0,'witnessed',0,'max_power',0,...
        'max_leak',0,'max_stat',0,'max_probe',0,'max_certificate',0,'max_rate',0,...
        'max_pair',0,'distance',Inf,'margin',Inf,'ranks',0);
    for g=1:50
        a=mod(g-1,25);
        if ~a
            page=read_data(home,sprintf('design-%s-%02d',label,g-1));
            assert(page.start==g-1 && numel(page.rows)==25)
        end
        r=at(page.rows,a+1);
        record=at(log.rows,g);
        assert(r.layout==g-1 && record.layout==g-1 && r.source.bank_prefix<=4096)
        u=reshape(geometry.folded(g,1:m,:),m,2);
        b=reshape(geometry.gain(g,1:m),m,1);
        noise=permute(reshape(z(g,:,:,:),count,n,m),[2 3 1]);
        small=at(coarse.rows,g);
        high=at(dense.rows,g);
        assert(isequal(small.python.(mode).chosen(:),r.source.coarse(1,:).'))
        assert(isequal(high.python.(mode).chosen(:),r.source.grid(:)))
        assert(numel(unique(r.source.screen))==4 && all(ismember(r.source.screen,0:255)))
        reference=reshape(prior.(mode).continuous(g,:,:),n,2);
        assert(max(abs(r.items.(r.selection.base).position-reference),[],'all')<1e-8)
        stat=zeros(16,1);
        scored=zeros(16,count,2);
        for j=1:16
            name=endpoints{j};
            item=r.items.(name);
            t=item.position;
            [f,grad,probe]=criterion(t,u,b,mode);
            [difference,sep,margin]=verify_terminal(t,grad,item,n);
            v.max_probe=max(v.max_probe,probe);
            v.max_stat=max(v.max_stat,abs(f-item.stat));
            v.max_certificate=max(v.max_certificate,difference);
            v.distance=min(v.distance,sep);
            v.margin=min(v.margin,margin);
            v.checked=v.checked+1;
            v.certified=v.certified+double(item.passed);
            stat(j)=f;
            if j==15
                ids=r.source.grid(:);
                expected=[32*floor(ids/d),(32+4*(n-4))*mod(ids,d)]/(10*(d-1))-1.6;
                assert(max(abs(expected-t),[],'all')<1e-12)
            end
            [~,idx]=sortrows(floor(t*1e9+.5),[1 2]);
            assert(isequal(idx,item.order(:)+1))
            for o=1:2
                if o==1,p=t;else,p=t(idx,:);end
                [y,power,leak]=physical(p,u,b,noise,mode);
                scored(j,:,o)=y;
                v.max_power=max(v.max_power,power);
                v.max_leak=max(v.max_leak,leak);
                v.evaluated=v.evaluated+numel(y);
            end
        end
        assert(abs(stat(15)-high.python.(mode).maximum)<1e-8 && stat(16)>=stat(15)-1e-8)
        assert(abs(r.items.coarse1.initial-small.python.(mode).maximum)<1e-8)
        for j=1:numel(methods)
            id=find(strcmp(endpoints,r.selection.(methods{j})));
            assert(isscalar(id) && ismember(id,pools{j}) && stat(id)>=max(stat(pools{j}))-1e-8)
        end
        orders={'raw','sorted'};
        for o=1:2
            side=orders{o};
            data=record.(side);
            x=scored(:,:,o);
            v.max_rate=max(v.max_rate,max(abs(mean(x(:,1:10),2)-data.original(:))));
            if full
                fresh=x(:,11:end);
                moments=[mean(fresh,2),mean(fresh(:,1:500),2),...
                         mean(fresh(:,501:end),2),std(fresh,0,2)/sqrt(1000)];
                target=[data.fresh(:),data.first(:),data.second(:),data.mc_se(:)];
                v.max_rate=max(v.max_rate,max(abs(moments-target),[],'all'));
                v.max_pair=max(v.max_pair,verify_rank(data.rank,stat,x,endpoints,r.selection));
                v.ranks=v.ranks+1;
                if o==1,keys={'base','mixed','dense','polished'};else,keys={'mixed'};end
                for key=keys
                    k=key{1};
                    id=find(strcmp(endpoints,r.selection.(k)));
                    target=witness.([side '_' k]);
                    assert(isequal(size(target),[50 1010]))
                    v.max_rate=max(v.max_rate,max(abs(x(id,:)-target(g,:))));
                    v.witnessed=v.witnessed+count;
                end
            end
        end
        if full
            difference=scored(:,11:end,2)-scored(:,11:end,1);
            se=std(difference,0,2)/sqrt(1000);
            v.max_pair=max(v.max_pair,max(abs(se-record.paired_label_se(:))));
        end
    end
    assert(v.checked==800 && v.evaluated==1600*count && v.witnessed==252500*full)
    assert(v.max_power<1e-8 && v.max_leak<1e-7 && v.max_stat<1e-8)
    assert(v.max_rate<1e-7 && v.max_pair<1e-7 && v.max_certificate<1e-7)
    assert(v.max_probe<1e-5 && v.distance>=.5-2.5e-9 && v.margin>=-2.5e-9)
    result.(mode)=v;
end
end


function data=read_data(root,name)
data=jsondecode(fileread(fullfile(root,[name '.json'])));
end


function item=at(rows,j)
if iscell(rows),item=rows{j};else,item=rows(j);end
end


function [f,grad,probe]=criterion(t,u,b,mode)
% Differentiate the Gram matrix one scalar coordinate at a time.
[n,m]=deal(size(t,1),numel(b));
V=exp(2i*pi*(t*u.'));
G=V'*V;
if strcmp(mode,'MRT')
    eta=201/101^2;
    B=(b*b.').*(1-eye(m));
    top=b.^2*(n^2+n*eta);
    denom=n*sum(b)+sum(B.*(n*eta+(100/101)^2*abs(G).^2),2);
    ratio=top./denom;
    factor=-top./(denom.*(top+denom))/log(2);
else
    R=((eye(m)+100*G/n)/101)\eye(m);
    d=real(diag(R));
    ratio=(b/m)./d;
    factor=-(b/m)./(d.*(d+b/m))/log(2);
end
f=sum(log2(1+ratio));
if nargout==1,return,end
grad=zeros(n,2);
for i=1:n
    for k=1:2
        dv=2i*pi*(V(i,:).*u(:,k).');
        P=V(i,:)'*dv;
        dG=P+P';
        if strcmp(mode,'MRT')
            change=2*(100/101)^2*sum(B.*real(conj(G).*dG),2);
        else
            change=-(100/(101*n))*real(diag(R*dG*R));
        end
        grad(i,k)=sum(factor.*change);
    end
end
unit=reshape(sin(1:2*n),n,2);
unit=unit/norm(unit,'fro');
h=1e-6;
diff=(criterion(t+h*unit,u,b,mode)-criterion(t-h*unit,u,b,mode))/(2*h);
probe=abs(diff-sum(unit.*grad,'all'));
end


function [err,sep,margin]=verify_terminal(t,grad,item,n)
a=item.audit;
assert(isequal(size(t),[n 2]) && all(isfinite(t),'all'))
center=[0 (n-4)/5];
cap=[1.6 1.6+(n-4)/5];
x=reshape((t-center).',[],1);
top=repmat(cap(:),n,1);
pair=nchoosek(1:n,2);
diff=t(pair(:,1),:)-t(pair(:,2),:);
sq=sum(diff.^2,2);
sep=sqrt(min(sq));
margin=min(top-abs(x));
slack=[sq-.25;top-x;top+x];
J=zeros(size(pair,1),2*n);
for k=1:size(pair,1)
    i=2*pair(k,1);
    j=2*pair(k,2);
    J(k,i-1:i)=2*diff(k,:);
    J(k,j-1:j)=-2*diff(k,:);
end
J=[J;-eye(2*n);eye(2*n)];
mu=zeros(size(slack));
ids=a.multiplier_indices(:)+1;
assert(numel(unique(ids))==numel(ids) && numel(ids)==numel(a.multipliers))
if ~isempty(ids)
    assert(all(ismember(ids,1:numel(slack))) && all(slack(ids)<=1.01e-7))
    mu(ids)=a.multipliers(:);
end
assert(all(isfinite(mu)) && all(mu>=0))
station=norm(reshape(grad.',[],1)+J'*mu,Inf);
complement=norm(slack.*mu,Inf);
err=max(abs([min(slack)-a.slack,station-a.station,complement-a.complement]));
assert(item.stat>=item.initial-1e-9 && item.limit==(item.steps>=320))
if item.kept
    assert(abs(item.returned-item.stat)<1e-9)
else
    assert(abs(item.initial-item.stat)<1e-9 && isfield(item,'rejected'))
end
if item.passed
    assert(item.status==0 && ~item.limit && item.kept && a.nnls)
    assert(max(station,complement)<1.001e-4 && min(slack)>=-2.5e-9)
end
end


function [y,err,leak]=physical(t,u,b,z,mode)
m=numel(b);
V=exp(2i*pi*(t*u.'));
H=(V.*(10*sqrt(b.'))+z)/sqrt(101);
if strcmp(mode,'MRT')
    W=H./sqrt(sum(abs(H).^2,[1 2]));
else
    W=complex(zeros(size(H)));
    for k=1:size(H,3)
        A=H(:,:,k);
        U=A/(A'*A);
        W(:,:,k)=U./sqrt(m*sum(abs(U).^2,1));
    end
end
err=max(abs(sum(abs(W).^2,[1 2])-1),[],'all');
A=abs(pagemtimes(H,'ctranspose',W,'none'));
leak=0;
if strcmp(mode,'ZF'),leak=max(A.*(1-eye(m)),[],'all');end
signal=sum((A.^2).*eye(m),2);
other=sum((A.^2).*(1-eye(m)),2);
y=reshape(sum(log2(1+signal./(1+other)),1),1,[]);
assert(all(isfinite(y)) && all(y>0))
end


function error=verify_rank(r,stat,x,keys,selection)
ids=[1:2 7:14];
keys=keys(ids);
x=x(ids,:);
f=stat(ids);
pairs=nchoosek(1:numel(ids),2);
i=pairs(:,1);j=pairs(:,2);
diff=f(i)-f(j);
use=abs(diff)>1e-8;
training=x(:,1:10);
fresh=x(:,11:end);
pair=fresh(i,:)-fresh(j,:);
se=std(pair,0,2)/sqrt(1000);
change=mean(pair,2);
resolved=use & abs(change)>max(1e-8,2*se);
assert(sum(use)==r.distinct && sum(resolved)==r.clear && r.pairs==45)
assert(sum(use & sign(diff).*change>1e-8)==r.fresh_agree)
assert(sum(resolved & sign(diff).*change>1e-8)==r.clear_agree)
assert(sum(use & sign(diff).*mean(training(i,:)-training(j,:),2)>1e-8)==r.original_agree)
assert(sum(use & abs(change)<=1e-8)==r.fresh_ties)
a=find(strcmp(keys,r.first));
b=find(strcmp(keys,r.second));
c=find(strcmp(keys,selection.mixed));
first=mean(fresh(:,1:500),2);
second=mean(fresh(:,501:end),2);
assert(max(first)-first(a)<1e-8 && max(second)-second(b)<1e-8)
training=(first(a)-first(c)+second(b)-second(c))/2;
testing=(second(a)-second(c)+first(b)-first(c))/2;
apparent=max(mean(fresh,2))-mean(fresh(c,:));
error=max(abs([se-r.pair_se(:);training-r.fit_gain;testing-r.test_gain;...
               apparent-r.apparent_best_gain]));
end
