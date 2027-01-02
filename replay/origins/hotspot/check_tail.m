function result=check_tail(folder,joint)
%CHECK_TAIL Reconstruct beam powers, probability and service of every user.
if ~nargin || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2,joint=false;end
if joint,directory='frame-risk';else,directory='reliability';end
dbgroups={'0db','4a','4b'};
files=dir(fullfile(folder,directory,'design-*.json'));
err=zeros(1,7);
total=0;slots=0;worst=0;scenes=[];
for a=1:numel(files)
    q=jsondecode(fileread(fullfile(files(a).folder,files(a).name)));
    assert(q.db==10*floor(q.scene/6) && q.U==1+mod(q.scene,6))
    scenes(end+1)=q.scene; %#ok<AGROW>
    [H,G,B,~,cfg,law]=channel_bank(['physical-' dbgroups{q.db/10+1}],q.U,0:999);
    assert(cfg.U==q.U && cfg.watts==100 && abs(q.target-10^.3)<1e-12 )
    k=16-q.U;
    if joint,assert(abs(k*q.chance-.0999)<1e-12)
    else,assert(q.chance==.0999),end
    for m={'NoRIS','TwoStage','AO'}
        method=m{1};
        output=q.rates.(method);
        seen=zeros(k,1);values=zeros(16,1000);
        sample=zeros(k,1);cdf=zeros(k,1);n=numel(q.slots);
        for i=1:n
            r=getone(q.trials,1+q.slots(i));
            ids=r.active(:)+1;t=r.attempts.(method);
            p=t.p(:);
            assert(t.solved && all(p>0) && numel(p)==1+numel(ids))
            seen(ids)=seen(ids)+1;
            name=q.source{1+r.source};
            assert(~isempty(regexp(name,'^(frames/slot|common-fields/field)-[0-9][0-9]\.json$','once')))
            old=jsondecode(fileread(fullfile(folder,name)));
            assert(old.db==q.db && old.U==q.U && old.target==q.target)
            if isfield(old,'active'),assert(all(ismember(ids-1,old.active))),end
            v=old.designs.(method);
            W=complex(v.W.real,v.W.imag);
            phase=complex(v.phase.real,v.phase.imag);
            X=complex(zeros(16));
            X(:,ids)=W(:,ids).*sqrt(p(1:end-1).')./vecnorm(W(:,ids));
            X(:,k+1:end)=W(:,k+1:end)*sqrt(p(end))/norm(W(:,k+1:end),'fro');
            D=H;
            if ~strcmp(method,'NoRIS')
                D(k+1:16,:,:)=D(k+1:16,:,:)+pagemtimes(B.*phase(:).',G);
            end
            S=abs(pagemtimes(D,X)).^2;
            idx=(1:17:256)'+256*(0:999);
            signal=S(idx);
            S(idx)=0;
            R=signal./(1+reshape(sum(S,2),16,1000));
            values=values+log2(1+R)/n;
            sample(ids)=mean(R(ids,:)<q.target,2);
            err(1)=max(err(1),abs(sum(abs(X(:)).^2)-100));
            for j=1:numel(ids)
                u=ids(j);mu=law.mean(u,:);var=law.variance(u,:);
                [cdf(u),bt]=count_cdf(X(:,u),X(:,[1:u-1,u+1:end]),mu,var,q.target);
                assert(cdf(u)<.1 && bt<1e-14)
                y=abs(mu*X).^2+var*abs(X).^2;
                power=y(u);y(u)=0;
                s=power/(1+sum(y));
                assert(s>q.target)
                err(2)=max([err(2),abs(t.miss(j)-cdf(u)),abs(cdf(u)-q.chance)]);
                err(3)=max(err(3),abs(t.moments(j)-s));
            end
            slots=slots+1;
        end
        assert(all(seen==1))
        if joint,assert(sum(cdf)<.1),end
        total=total+k;
        worst=max([worst;cdf]);
        err(4)=max(err(4),max(abs(sum(values(k+1:end,:),1)'-output.samples(:))));
        err(5)=max(err(5),max(abs(mean(values(1:k,:),2)-output.frame_rates(:))));
        err(6)=max(err(6),max(abs(sample-output.sample(:))));
        err(7)=max(err(7),max(abs(cdf-output.conditional(:))));
    end
end
assert(isequal(sort(scenes),0:17) && total==675 && max(err)<1e-7)
result=struct('links',total,'slots',slots,'max_miss_probability',worst,'errors',err);
end

function t=getone(x,i)
if iscell(x),t=x{i};else,t=x(i);end
end
