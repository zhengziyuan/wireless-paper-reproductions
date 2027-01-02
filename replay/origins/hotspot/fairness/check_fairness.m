function out=check_fairness()
% Independent fixed-phase certificates and schedule reconstruction.
d=fileparts(mfilename('fullpath'));
addpath(fileparts(d),'-begin')
[H,G,B,~,cfg,L]=channel_bank('physical-4b',6,0:999);
assert(cfg.ratio==100 && cfg.watts==100 && cfg.U==6)
plans=jsondecode(fileread(fullfile(d,'schedules.json')));
tab=readtable(fullfile(d,'summary.csv'),'Delimiter',',','TextType','string');
users=readtable(fullfile(d,'users.csv'),'Delimiter',',','TextType','string');
tau=10^.3; count=0; certified=0; margin=Inf; width=0;
err=zeros(1,8); totals=zeros(9,1000);
assert(numel(plans)==9 && height(tab)==9 && height(users)==144)
for m=1:9
    s=one(plans,m);
    n=numel(s.slots);
    assert(strcmp(tab.policy(m),s.name) && n==tab.slots(m))
    assert(n==1+5*(m>5) && s.surface==~ismember(m,[1 3 6]))
    assert(min(s.time)>0 && abs(sum(s.time)-1)<1e-12)
    proxy=zeros(16,1); physical=zeros(16,1000);
    outage=zeros(10,1); duty=zeros(16,1);
    for j=1:n
        v=one(s.slots,j);
        a=v.phase(:); X=complex(v.real,v.imag);
        if j==1,hold=a;end
        if m~=9,assert(isequal(hold,a)),end
        ix=[(1:10)';11+v.ids(:)];
        if n==1,assert(isequal(ix,(1:16)'))
        else,assert(isequal(ix,[(1:10)';10+j])),end
        dslot=s.time(j);
        duty(ix)=duty(ix)+dslot;
        assert(all(vecnorm(X(:,setdiff(1:16,ix)))==0))
        W=exp(1i*a.');
        M=L.mean(17:end,:);
        C=zeros(16,16,16);
        gain=zeros(16,16);
        for i=1:16
            z=L.mean(i,:); var=L.variance(i,:);
            extra=zeros(16);
            if i>10 && s.surface
                r=L.ground(i-10,:).*W;
                z=z+r*M;
                extra=L.diffuse*(M'*M);
                var=var+(abs(r).^2+L.diffuse)*L.variance(17:end,:);
            end
            C(:,:,i)=z'*z+diag(var)+extra;
            gain(i,:)=real(sum(conj(X).*(C(:,:,i)*X),1));
        end
        sig=diag(gain);
        ratio=sig./(1+sum(gain-diag(sig),2));
        err(1)=max(err(1),abs(norm(X,'fro')^2-100));
        assert(min(ratio(1:10))>=tau-1e-8)
        if m>2
            err(2)=max(err(2),max(abs(ratio(ix(11:end))-v.common)));
            assert(min(ratio(ix(11:end)))>0)
            y=v.proof.prices(:);
            assert(numel(y)==numel(ix) && min(y)>0 && sum(y)>100+1e-9)
            C=C(:,:,ix);
            R=eye(16)+sum(C.*reshape(y,1,1,[]),3);
            upper=v.proof.upper;
            assert(upper>v.common && upper-v.common<1e-4*max(1,v.common))
            width=max(width,upper-v.common);
            for i=1:numel(ix)
                goal=tau;
                if i>10, goal=upper;end
                bound=R-(1+1/goal)*y(i)*C(:,:,i);
                margin=min(margin,min(eig((bound+bound')/2)));
            end
            certified=certified+1;
        end
        proxy=proxy+dslot*log2(1+ratio);
        A=H;
        if s.surface
            A(11:end,:,:)=A(11:end,:,:)+pagemtimes(B.*W,G);
        end
        rates=abs(pagemtimes(A,X)).^2;
        loc=(1:17:256)'+256*(0:999);
        sig=rates(loc);
        rates(loc)=0;
        q=sig./(1+reshape(sum(rates,2),16,1000));
        physical=physical+dslot*log2(1+q);
        outage=outage+dslot*mean(q(1:10,:)<tau,2);
        count=count+1;
    end
    part=users(16*(m-1)+(1:16),:);
    assert(all(part.policy==tab.policy(m)) && all(part.terminal==(1:16)'))
    err(3)=max([err(3),max(abs(proxy-part.moment)),abs(sum(proxy(11:16))-tab.stat_sum(m)),...
        abs(min(proxy(11:16))-tab.stat_min(m)),max(abs(duty-part.duration))]);
    err(4)=max(err(4),max(abs(mean(physical,2)-part.average)));
    err(5)=max([err(5),max(abs(outage-part.outage(1:10))),abs(max(outage)-tab.peak_outage(m))]);
    err(6)=max([err(6),abs(min(mean(physical(11:16,:),2))-tab.worst_average(m)),...
        abs(mean(min(physical(11:16,:),[],1))-tab.average_min(m))]);
    if m>2,assert(max(proxy(11:16))-min(proxy(11:16))<1e-8),end
    total=sum(physical(11:16,:),1);
    totals(m,:)=total;
    err(7)=max([err(7),abs(mean(total)-tab.mean(m)),abs(std(total)/sqrt(1000)-tab.se(m)),...
        max(abs(std(physical,0,2)/sqrt(1000)-part.se))]);
    if m>=2
        diff=total-totals(2,:);
        err(8)=max([err(8),abs(mean(diff)-tab.vs_ao(m)),abs(std(diff)/sqrt(1000)-tab.paired_se(m))]);
    end
end
assert(all(isfinite(err)) && max(err)<1e-7 && margin>0 && count==29 && certified==27)
out=struct('slots',count,'brackets',certified,'margin',margin,'width',width,'errors',err);
end

function q=one(z,i)
if iscell(z),q=z{i};else,q=z(i);end
end
