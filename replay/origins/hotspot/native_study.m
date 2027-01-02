function [q,traces]=native_study(panel,index,ids,methods,pilot,watch)
%NATIVE_STUDY Independently solve the reduced instantaneous downlink.
%   q=native_study('4b',6,0:49,{'Direct','Random','Joint'});
% Identical channel identifiers are used in every mode. The Newton equations
% for prices are distinct from the fixed-receiver power updates in Python.
% Optional zero-based identifiers in WATCH record terminal controls and
% objective histories. The original optimization and its batches are unchanged.
if nargin<6,watch=[];end
if nargin<5,pilot=false;end
if nargin<1,panel='4b';end
if nargin<2,index=6;end
if nargin<3,ids=0:999;end
if nargin<4,methods={'Direct','Random','Trust','Alternating','Joint','Polished'};end
assert(numel(methods)==numel(unique(methods)))
assert(numel(unique(ids))==numel(ids))
[H,G,B,t,y]=channel_bank(panel,index,ids);
budget=[y.watts y.threshold];
[p,ok,condition]=admit_channels(H,y.U,budget);
assert(any(ok),'No admitted draws in this interval')
condition.excluded=ids(~ok);
H=H(:,:,ok);G=G(:,:,ok);B=B(:,:,ok);
t=t(:,ok);p=p(:,ok);
q=struct('panel',panel,'index',index,'admitted',ids(ok),'excluded',ids(~ok),...
    'screen',condition,'profile',y);
traces=struct();
[available,spots]=ismember(watch,q.admitted);
assert(all(available) && numel(unique(watch))==numel(watch))
for idx=1:numel(methods)
    tag=methods{idx};
    assert(ismember(tag,{'Direct','Random','Trust','Normalized','Alternating','Joint','Polished'}))
    clock=tic;
    switch tag
        case {'Trust','Normalized'}
            c=1;
            if strcmp(tag,'Normalized'),c=sqrt(y.watts/25);end
            [a,phase]=native_phase(H.*c,G.*c,B,t);
            z=optimize(H,G,B,a,p,'Random',[],pilot,budget);
            z.active_pass=z.pass;
            z.failed=union(z.failed(:),phase.pending(:));
            z.blocked=union(z.blocked(:),phase.blocked(:));
            z.pass=size(t,2)-numel(z.failed);
            phase.pending=q.admitted(1+phase.pending);
            phase.blocked=q.admitted(1+phase.blocked);
            z.phase=phase;
        case 'Alternating'
            [z,s0,t0,traces.Alternating]=alternate(H,G,B,t,p,pilot,budget,spots);
        case 'Polished'
            assert(isfield(q,'Alternating'),'Run the alternating method first')
            z=optimize(H,G,B,t0,p,'Joint',s0,pilot,budget);
            assert(min(z.rates-q.Alternating.rates)>-1e-7)
        otherwise
            [z,traces.(tag)]=optimize(H,G,B,t,p,tag,[],pilot,budget,spots);
    end
    z.seconds=toc(clock);
    z.failed=q.admitted(1+z.failed);
    z.blocked=q.admitted(1+z.blocked);
    q.(tag)=z;
end
end


function [q,record]=optimize(H,G,B,t,p0,tag,w,pilot,budget,spots)
if nargin<10,spots=[];end
u=size(B,1); m=size(B,2);N=size(H,3); D=m+u;
if isempty(w),w=ones(u,N)/u;end
joint=strcmp(tag,'Joint');
surface=~strcmp(tag,'Direct');
if ~surface,t(:)=0;end
s=price_channels(H,G,B,t,w,p0,[],surface,pilot,budget);
v=s.rate;prices=s.power;gs=s.gs;gp=s.gp;
tol=1e-5;limit=600;
path=zeros(N,limit+1);path(:,1)=v(:);
steps=zeros(1,N);calls=ones(1,N);blocked=false(1,N);restarts=steps;
scale=ones(1,N)*min(.1,1/u^2);
if joint
    x=[sqrt(w)/.14;t];
    gradient=convert(x(1:u,:),w,gs,gp);
    A=repmat(eye(D),1,1,N);
end
for j=1:limit
    pg=max(gs,[],1)-sum(gs.*w,1);
    ag=joint*sqrt(sum(gp.^2,1));
    a=find((pg>tol | ag>tol) & ~blocked);
    if isempty(a)
        path(:,j+1:end)=repmat(v(:),1,limit-j+1);
        break
    end
    steps(a)=steps(a)+1;
    if joint
        d=reshape(pagemtimes(A(:,:,a),reshape(gradient(:,a),D,1,[])),D,[]);
        factor=max([ones(1,numel(a));max(abs(d(u+1:end,:)),[],1)/pi;...
            2*sqrt(sum(d(1:u,:).^2,1)./sum(x(1:u,a).^2,1))],[],1);
        d=d./factor;
        rescue=pg(a)>tol & max(abs(gradient(:,a)),[],1)<1e-5;
        if any(rescue)
            A(:,:,a(rescue))=repmat(eye(D),1,1,sum(rescue));
            restarts(a(rescue))=restarts(a(rescue))+1;
        end
    end
    for line=0:(24+joint)
        if joint
            trial=x(:,a)+d;
            slope=sum(gradient(:,a).*d,1);
            if any(rescue)
                take=a(rescue);
                s1=simplex(w(:,take)+gs(:,take)*(.5^line/u^2));
                trial(1:u,rescue)=sqrt(s1).*(1-2*(x(1:u,take)<0))/.14;
                trial(u+1:end,rescue)=t(:,take);
                slope(rescue)=sum(gs(:,take).*(s1-w(:,take)),1);
            end
            b=trial(1:u,:).^2;
            w1=b./sum(b,1);
            t1=trial(u+1:end,:);
        else
            w1=simplex(w(:,a)+gs(:,a).*scale(a));
            t1=t(:,a);
            slope=sum(gs(:,a).*(w1-w(:,a)),1);
        end
        news=price_channels(H(:,:,a),G(:,:,a),B(:,:,a),t1,w1,p0(:,a),prices(:,a),surface,pilot,budget);
        calls(a)=calls(a)+1;
        assert(min(slope)>-1e-8)
        good=news.rate>=v(a)+1e-4*max(0,slope);
        keep=a(good);
        if any(good)
            if joint
                x1=trial(:,good);
                next=convert(x1(1:u,:),w1(:,good),news.gs(:,good),news.gp(:,good));
                A(:,:,keep)=update(A(:,:,keep),x1-x(:,keep),gradient(:,keep)-next);
                gradient(:,keep)=next;x(:,keep)=x1;
            else
                delta=w1(:,good)-w(:,keep);
                den=sum(delta.*(gs(:,keep)-news.gs(:,good)),1);
                num=sum(delta.^2,1);
                a1=scale(keep);
                positive=den>0 & num>1e-25;
                a1(positive)=num(positive)./den(positive);
                wide=den<=0 & num>1e-25;
                a1(wide)=1.5*a1(wide);
                scale(keep)=min(2,max(1e-9,a1));
            end
            w(:,keep)=w1(:,good);t(:,keep)=t1(:,good);
            v(keep)=news.rate(good);prices(:,keep)=news.power(:,good);
            gs(:,keep)=news.gs(:,good);gp(:,keep)=news.gp(:,good);
        end
        a=a(~good);
        if isempty(a),break,end
        if joint,d=.5*d(:,~good);rescue=rescue(~good);
        else,scale(a)=.5*scale(a);end
    end
    blocked(a)=true;
    path(:,j+1)=v(:);
end
z=backmap(H,G,B,t,prices,surface,budget);
pg=max(gs,[],1)-sum(gs.*w,1);
ag=joint*sqrt(sum(gp.^2,1));
ok=(pg<=tol & ag<=tol & ~blocked);
assert(max(abs(sum(z.rates,1)-v))<1e-7 && min(diff(path,1,2),[],'all')>=0)
record=trace_data(spots,w,t,path,pg,ag,steps);
q=struct('rates',v(:),'mean_user',mean(z.rates,2),'mean_path',mean(path,1),...
    'pass',sum(ok),'failed',find(~ok)-1,'blocked',find(blocked)-1,'gap',max(pg),...
    'angle',max(ag),'max_power',max(abs(z.power-budget(1))),'min_margin',min(z.margin),...
    'mean_calls',mean(calls),'mean_steps',mean(steps),'resets',sum(restarts),...
    'max_return_error',max(abs(sum(z.rates,1)-v)));
end

function x=simplex(v)
s=sort(v,1,'descend');
threshold=(cumsum(s,1)-1)./(1:size(s,1))';
a=sum(s>threshold,1);
x=max(0,v-threshold(sub2ind(size(s),a,1:size(s,2))));
x=x./sum(x,1);
end

function g=convert(z,w,s,t)
g=[2*z.*(s-sum(w.*s,1))./sum(z.^2,1);t];
end

function A=update(A,dx,dy)
den=sum(dx.*dy,1);
use=den>max(1e-17,1e-9*sqrt(sum(dx.^2,1).*sum(dy.^2,1)));
if ~any(use),return,end
n=size(dx,1);
v=reshape(dx(:,use)./den(use),n,1,[]);
y=reshape(dy(:,use),n,1,[]);
p=pagemtimes(A(:,:,use),y);
q=.5*(reshape(den(use),1,1,[])+sum(p.*y,1)).*v-p;
r=pagemtimes(v,permute(q,[2 1 3]));
A(:,:,use)=A(:,:,use)+r+permute(r,[2 1 3]);
end

function [out,w,t,record]=alternate(H,G,B,t,p0,pilot,budget,spots)
u=size(B,1);m=size(B,2);N=size(H,3);
w=ones(u,N)/u;
y=price_channels(H,G,B,t,w,p0,[],true,pilot,budget);
v=y.rate;prices=y.power;gs=y.gs;gp=y.gp;
tol=1e-5;limit=100;path=zeros(N,limit+1);path(:,1)=v(:);
steps=zeros(1,N);calls=ones(1,N);reject=zeros(2,N);
scale=ones(1,N)/u^2;
A=repmat(eye(m),1,1,N);initial=eye(m);
for it=1:limit
    live=max(gs,[],1)-sum(w.*gs,1)>tol | sqrt(sum(gp.^2,1))>tol;
    if ~any(live)
        path(:,it+1:end)=repmat(v(:),1,limit-it+1);
        break
    end
    steps(live)=steps(live)+1;
    for block=1:2
        if block==1
            a=find(live & max(gs,[],1)-sum(w.*gs,1)>tol);
        else
            a=find(live & sqrt(sum(gp.^2,1))>tol);
            if ~isempty(a)
                d=reshape(pagemtimes(A(:,:,a),reshape(gp(:,a),m,1,[])),m,[]);
                d=d./max(1,max(abs(d),[],1)/pi);
            end
        end
        if isempty(a),continue,end
        for line=0:23
            if block==1
                proposal=simplex(w(:,a)+gs(:,a).*scale(a));
                theta=t(:,a);
                prediction=sum(gs(:,a).*(proposal-w(:,a)),1);
            else
                proposal=w(:,a);
                theta=t(:,a)+d;
                prediction=sum(gp(:,a).*d,1);
            end
            s=price_channels(H(:,:,a),G(:,:,a),B(:,:,a),theta,proposal,p0(:,a),prices(:,a),true,pilot,budget);
            calls(a)=calls(a)+1;
            accept=s.rate>=v(a)+1e-4*max(0,prediction);
            b=a(accept);
            if ~isempty(b)
                if block==2
                    A(:,:,b)=update(A(:,:,b),d(:,accept),gp(:,b)-s.gp(:,accept));
                else
                    dx=proposal(:,accept)-w(:,b);
                    den=sum(dx.*(gs(:,b)-s.gs(:,accept)),1);
                    step=2*scale(b);
                    ok=den>1e-24;
                    step(ok)=sum(dx(:,ok).^2,1)./den(ok);
                    scale(b)=min(1,max(1e-9,step));
                end
                w(:,b)=proposal(:,accept);t(:,b)=theta(:,accept);
                prices(:,b)=s.power(:,accept);
                v(b)=s.rate(accept);gs(:,b)=s.gs(:,accept);gp(:,b)=s.gp(:,accept);
            end
            a=a(~accept);
            if isempty(a),break,end
            if block==1,scale(a)=.5*scale(a);
            else,d=.5*d(:,~accept);end
        end
        if ~isempty(a)
            reject(block,a)=reject(block,a)+1;
            if block==1,scale(a)=1/u^2;
            else,A(:,:,a)=repmat(initial,1,1,numel(a));end
        end
    end
    path(:,it+1)=v(:);
end
z=backmap(H,G,B,t,prices,true,budget);
pg=max(gs,[],1)-sum(gs.*w,1);ag=sqrt(sum(gp.^2,1));
ok=pg<=tol & ag<=tol;
assert(max(abs(sum(z.rates,1)-v))<1e-7 && min(diff(path,1,2),[],'all')>=0)
record=trace_data(spots,w,t,path,pg,ag,steps);
out=struct('rates',v(:),'mean_user',mean(z.rates,2),'mean_path',mean(path,1),...
    'pass',sum(ok),'failed',find(~ok)-1,'blocked',[],'gap',max(pg),...
    'angle',max(ag),'max_power',max(abs(z.power-budget(1))),'min_margin',min(z.margin),...
    'mean_calls',mean(calls),'mean_steps',mean(steps),'resets',sum(reject,'all'),...
    'max_return_error',max(abs(sum(z.rates,1)-v)),'AO20',path(:,21));
end

function record=trace_data(spots,w,t,path,pg,ag,steps)
record=cell(numel(spots),1);
for j=1:numel(spots)
    i=spots(j);
    record{j}=struct('shares',w(:,i),'angles',t(:,i),'history',path(i,:),...
        'share_gap',pg(i),'angle_norm',ag(i),'steps',steps(i));
end
end
