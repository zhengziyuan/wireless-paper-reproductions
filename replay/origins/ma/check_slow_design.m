function report = check_slow_design(root,keys)
% Independent per-element MATLAB SCA and MM trajectory replay.
% Rebuild one array per setting from input statistics and geometry.
% The saved answer is opened only for the operating parameters, then
% compared to the solved result. No toolbox optimization call is used.
if nargin<1 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<2
    keys={'p-100-30','p-6-30','a-6-6-5','k-4-40','m-8-100-7'};
end
geo=readInput(root,'inputs','geometry');
checks=cell(1,2*numel(keys));
count=0;
for entry=1:numel(keys)
    key=keys{entry};
    source=readInput(root,'results',key);
    cfg=source.setup;
    layout=1;
    u=reshape(geo.folded(layout,1:cfg.m,:),cfg.m,2);
    beta=geo.gain(layout,1:cfg.m).';
    for label={'MRT','ZF'}
        name=label{1};
        record=solveOne(name,cfg,u,beta);
        expect=source.(name);
        reference=reshape(expect.positions(layout,:,:),cfg.n,2);
        e=norm(record.t-reference,'fro');
        f=abs(record.objective-expect.objective(layout));
        h=abs(record.bound-expect.bound(layout));
        z=0;
        if cfg.trace>0
            terminal=reshape(expect.trace.terminal(layout,:,:),cfg.n,2);
            z=norm(record.last-terminal,'fro');
        end
        assert(record.first==expect.first(layout) && max([e,f,h,z])<2e-5,...
            'Trajectory mismatch %s %s, first %d / %d, errors %.3g %.3g %.3g %.3g',...
            key,name,record.first,expect.first(layout),e,f,h,z);
        count=count+1;
        checks{count}=struct('key',key,'mode',name,'layout',layout,...
            'first',record.first,'sweeps',record.sweeps,'moves',record.sweeps*cfg.n,...
            'boundary_steps',record.faces,'position_error',e,'objective_error',f,...
            'lower_error',h,'sweep_600_error',z,'minimum_slack',record.slack,...
            'largest_support',record.maximum);
    end
end
report=struct('total',count,'checks',{checks});
end

function x=readInput(root,folder,name)
x=jsondecode(fileread(fullfile(root,folder,[name '.json'])));
end

function record=solveOne(mode,c,u,b)
n=c.n;
idx=(0:n-1).';
t=c.pitch*[mod(idx,n/2)-(n/2-1)/2,floor(idx/(n/2))-.5];
old=.01;
first=0;
faces=0;
worst=0;
minimum=0;
box=c.aperture*[n/4,1];
target=objective(mode,c,t,u,b);
for sweep=1:10000
    for j=1:n
        if strcmp(mode,'MRT')
            [g,rho]=mrtStep(c,t,u,b,j);
            offset=[];
        else
            [g,rho,offset]=zfStep(c,t,u,b,j);
        end
        h=t(j,:);
        diff=t([1:j-1,j+1:n],:)-h;
        normal=[eye(2);-eye(2);2*diff];
        rhs=[(box-h).';(box+h).';sum(diff.^2,2)-.25];
        [move,change,face,certificate]=minorant(g,rho,offset,normal,rhs);
        faces=faces+face;
        worst=max(worst,certificate);
        t(j,:)=h+move.';
        lower=target+change;
        target=objective(mode,c,t,u,b);
        minimum=min(minimum,target-lower);
        assert(change>=-1e-10 && minimum>=-1e-8 && worst<1e-7);
    end
    relative=(lower-old)/old;
    assert(relative>=-1e-8);
    old=lower;
    if first==0 && relative<5e-5
        first=sweep;
        terminal=t;
        value=target;
        bound=lower;
    end
    if sweep==c.trace, last=t; end
    if first>0 && sweep>=c.trace, break; end
end
assert(first>0);
if c.trace==0, last=t; end
record=struct('first',first,'sweeps',sweep,'t',terminal,'last',last,...
    'objective',value,'bound',bound,'faces',faces,'slack',minimum,'maximum',worst);
end

function f=objective(mode,c,t,u,b)
n=c.n; m=c.m; K=c.kappa;
h=exp(2i*pi*t*u.');
s=h'*h;
if strcmp(mode,'MRT')
    gain=c.power*b;
    pedestal=n*(2*K+1)/(1+K)^2;
    cross=(K/(1+K))^2*abs(s).^2+pedestal;
    cross(1:m+1:end)=0;
    snr=gain.^2*(n^2+pedestal)./(n*sum(gain)+gain.*(cross*gain));
else
    A=(eye(m)+K/n*s)/(1+K);
    r=real(diag(A\eye(m)));
    snr=(c.power*(n-m)/m)*b./r;
end
f=sum(log2(1+snr));
end

function [g,rho]=mrtStep(c,t,u,b,j)
n=c.n; m=c.m; K=c.kappa;
tau=2*pi;
v=exp(1i*tau*t*u.');
s=v'*v;
single=v(j,:)'*v(j,:);
gain=c.power*b;
ped=n*(2*K+1)/(1+K)^2;
ratio=(K/(1+K))^2;
g=zeros(1,2);
rho=0;
for i=1:m
    delta=u-u(i,:);
    weights=gain(i)*gain;
    weights(i)=0;
    total=n*sum(gain)+sum(weights.*(ped+ratio*abs(s(:,i)).^2));
    desired=gain(i)^2*(n^2+ped);
    scalar=desired/(log(2)*total*(total+desired));
    cross=weights*ratio;
    d=imag(conj(s(i,:)).*single(i,:)).';
    g=g+2*tau*scalar*((cross.*d).'*delta);
    D=abs(delta);
    B=D'*(D.*(cross.*abs(s(:,i)-single(:,i))));
    rho=rho+2*tau^2*scalar*max(eig((B+B')/2));
end
end

function [g,rho,offset]=zfStep(c,t,u,b,j)
n=c.n; m=c.m; K=c.kappa;
tau=2*pi;
q=K/(1+K);
v=exp(1i*tau*t*u.');
row=v(j,:);
v(j,:)=[];
A=(eye(m)/(1+K)+q/n*(v'*v))\eye(m);
A=(A+A')/2;
Y=(n/m)*eye(m)+q*A;
top=real(row*Y*row');
g=zeros(m,2);
rho=zeros(m,1);
offset=zeros(m,1);
for i=1:m
    X=A(i,i)*Y-q*A(:,i)*A(i,:);
    X=(X+X')/2;
    denom=real(row*X*row');
    assert(denom>0);
    r=top/denom;
    z=(2/denom)*row*(Y-r*(X-max(eig(X))*eye(m)));
    g(i,:)=-tau*imag(conj(z).*row)*u;
    D=abs(u);
    B=D'*(D.*abs(z).');
    rho(i)=tau^2*max(eig((B+B')/2));
    offset(i)=r+m/(c.power*b(i)*(n-m));
end
end

function [x,value,boundary,err]=minorant(g,rho,base,A,b)
if isempty(base)
    x=g.'/rho;
else
    x=zeros(2,1);
    for k=1:50
        d=base+g*x-rho*(x'*x)/2;
        R=(g-rho*x.')./d;
        grad=sum(R,1).';
        curvature=sum(rho./d)*eye(2)+R'*R;
        p=curvature\grad;
        if norm(p)<1e-14, break; end
        fraction=1;
        for i=1:40
            trial=x+fraction*p;
            y=base+g*trial-rho*(trial'*trial)/2;
            if min(y)>0 && sum(log(y./d))>=1e-4*fraction*(grad'*p)-1e-14
                break;
            end
            fraction=fraction/2;
        end
        x=trial;
    end
end
[value,grad]=score(g,rho,base,x);
boundary=max(A*x-b)>1e-12;
if ~boundary
    % The box alone supplies a cheap support upper bound.
    corner=b(1:2);
    use=grad<0;
    low=-b(3:4);
    corner(use)=low(use);
    err=grad.'*(corner-x);
    if err<1e-7, return; end
end
x=zeros(2,1);
value=0;
vertices=zeros(2,0);
for i=1:size(A,1)
    normal=A(i,:).';
    z=normal*b(i)/(normal'*normal);
    unit=[-normal(2);normal(1)]/norm(normal);
    slopes=A*unit;
    rhs=b-A*z;
    if any(rhs(abs(slopes)<1e-13)<-1e-11), continue; end
    pos=slopes>1e-13;
    neg=slopes< -1e-13;
    hi=min(rhs(pos)./slopes(pos));
    lo=max(rhs(neg)./slopes(neg));
    if hi<lo-1e-12, continue; end
    vertices=[vertices,z+unit*[lo,hi]]; %#ok<AGROW>
    if isempty(base)
        alpha=max(lo,min(hi,(g*unit)/rho));
    else
        center=(g*unit)./rho;
        delta=center.^2+2*(base+g*z)./rho-z'*z;
        if min(delta)<=0, continue; end
        lo=max(lo,max(center-sqrt(delta)));
        hi=min(hi,min(center+sqrt(delta)));
        if hi<=lo, continue; end
        for k=1:60
            alpha=(lo+hi)/2;
            trial=z+unit*alpha;
            y=base+g*trial-rho*(trial'*trial)/2;
            if min(y)<=0, break; end
            if sum((g*unit-rho*alpha)./y)>0
                lo=alpha;
            else
                hi=alpha;
            end
        end
    end
    trial=z+unit*alpha;
    v=score(g,rho,base,trial);
    if v>value
        value=v;
        x=trial;
    end
end
[~,grad]=score(g,rho,base,x);
err=max(grad.'*(vertices-x));
assert(~isempty(err) && max(A*x-b)<1e-10);
end

function [value,gradient]=score(g,rho,base,s)
delta=g*s-rho*(s'*s)/2;
r=g-rho*s.';
if isempty(base)
    value=delta;
    gradient=r.';
elseif min(base+delta)>0
    value=sum(log1p(delta./base))/log(2);
    gradient=sum(r./(base+delta),1).'/log(2);
else
    value=-inf;
    gradient=[nan;nan];
end
end
