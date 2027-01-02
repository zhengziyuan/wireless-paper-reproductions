function result=check_shared(folder,frames)
%CHECK_SHARED Verify unit conventions, protective power brackets and every rate.
if ~nargin || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2,frames=false;end
names={'0db','4a','4b'};states=0;comparisons=0;passed=0;total=0;errors=zeros(1,7);
profiles={'common','requested'};
if frames
    files=dir(fullfile(folder,'frames','slot-*.json'));
    plan=jsondecode(fileread(fullfile(folder,'frame-plan.json')));
else
    files=dir(fullfile(folder,'common-fields','field-*.json'));
end
% Read each saved design once, outside the geometry loop.
records=cell(numel(files),1);
for h=1:numel(files)
    records{h}=jsondecode(fileread(fullfile(files(h).folder,files(h).name)));
end
gap=Inf;bound=Inf;required=0;selected=0;
for d=1:3
    db=10*(d-1);
    gates=jsondecode(fileread(fullfile(folder,sprintf('common-limit-%d.json',db))));
    for u=1:6
        [H,G,B,~,cfg,L]=channel_bank(['physical-' names{d}],u,0:999);
        assert(cfg.ratio==10^(db/10) && cfg.U==u && cfg.watts==100)
        k=16-u;
        s=getone(gates,u);
        assert(s.db==db && s.U==u)
        R=zeros(16,16,k);
        for i=1:k
            r=L.mean(i,:);R(:,:,i)=r'*r+diag(L.variance(i,:));
        end
        for j=1:3
            rec=getone(s.bounds,j);
            cost=[.02,.01,0];
            [x,y]=validate_budget(R,cost(j),rec);
            gap=min(x,gap);bound=min(y,bound);
        end
        if frames
            setting=getone(plan,(d-1)*6+u);
            assert(s.profiles.requested.feasible==setting.simultaneous)
            required=required+(~setting.simultaneous)*numel(setting.parts);
            seen=zeros(k,1);
        else
            required=required+1+double(s.profiles.requested.feasible);
        end
        for h=1:numel(files)
            q=records{h};
            if q.U~=u || q.db~=db, continue,end
            if frames
                assert(~setting.simultaneous && q.scene==(d-1)*6+u-1)
                g=getone(setting.parts,q.slot+1);
                assert(isequal(q.active(:),g.users(:)))
                active=q.active(:)+1;
                seen(active)=seen(active)+1;
                gate=g.gate;
                assert(abs(q.target-10^.3)<1e-12)
            else
                active=(1:k)';
                gate=s.profiles.(q.profile);
                if strcmp(q.profile,profiles{2}),assert(abs(q.target-10^.3)<1e-12),end
            end
            assert(gate.feasible && abs(q.target-gate.target)<1e-12 && q.starts==50)
            for m={'NoRIS','TwoStage','AO'}
                z=q.designs.(m{1});
                X=complex(z.W.real,z.W.imag);
                p=complex(z.phase.real,z.phase.imag);
                surf=double(~strcmp(m{1},'NoRIS'));
                rates=zeros(16,16);
                for i=1:16
                    Z=L.mean(i,:)*X;
                    C=L.variance(i,:)*abs(X).^2;
                    if i>k && surf
                        A=L.mean(17:end,:)*X;
                        r=L.ground(i-k,:).*p(:).';
                        Z=Z+r*A;
                        C=C+L.diffuse*sum(abs(A).^2,1)+...
                          (abs(r).^2+L.diffuse)*(L.variance(17:end,:)*abs(X).^2);
                    end
                    rates(i,:)=abs(Z).^2+C;
                end
                stat=ratio(rates);
                actual=sum(log2(1+stat(k+1:16)));
                assert(min(stat(active))>q.target-1e-7)
                inactive=setdiff(1:k,active);
                assert(all(vecnorm(X(:,inactive))<1e-10))
                V=H;
                if surf
                    V(k+1:16,:,:)=V(k+1:16,:,:)+pagemtimes(B.*p(:).',G);
                end
                S=abs(pagemtimes(V,X)).^2;
                idx=(1:17:256)'+256*(0:999);
                signal=S(idx);
                S(idx)=0;
                r=signal./(1+reshape(sum(S,2),16,1000));
                f=log2(1+r);
                t=sum(f(k+1:end,:),1);
                given=z.mc.outage(:);
                if iscell(given),given=cell2mat(given(active));else,given=given(active);end
                errs=[abs(sum(abs(X(:)).^2)-100),max(abs(abs(p)-1)),max(abs(stat-z.sinr(:))),...
                    abs(actual-z.score),max(abs(t'-z.mc.samples(:))),...
                    max(abs(mean(f,2)-z.mc.users(:))),max(abs(mean(r(active,:)<q.target,2)-given(:)))];
                errors=max(errors,errs);
                record=zeros(1,50);
                for j=1:50
                    a=getone(z.trials,j);
                    assert(a.seed==j-1 && a.power_error<1e-7 && a.protection_margin>=-1e-8)
                    stopped=a.active_gap<=1e-5 && a.phase_norm<=1e-6;
                    if strcmp(m{1},'AO'),stopped=stopped && ~isempty(a.change) && a.change<1e-4;end
                    assert(a.stopped==stopped)
                    record(j)=a.score;passed=passed+stopped;
                    selected=selected+(j==z.index+1 && stopped);
                end
                total=total+50;
                assert(abs(max(record)-actual)<1e-8 && abs(record(z.index+1)-actual)<1e-8)
                states=states+1;comparisons=comparisons+numel(t);
            end
        end
        if frames,assert(all(seen==double(~setting.simultaneous))),end
    end
end
assert(gap>0 && bound>0 && states==required*3 && numel(files)==required && max(errors)<1e-7)
result=struct('states',states,'trials',comparisons,'stops',passed,'attempts',total,'selected_stops',selected,'gap',gap,'bound',bound,'errors',errors);
end

function x=ratio(a)
z=diag(a);a(1:17:end)=0;
x=z./(1+sum(a,2));
end
function q=getone(t,j)
if iscell(t),q=t{j};else,q=t(j);end
end

function [a,d]=validate_budget(R,cost,rec)
U=rec.upper/(1+rec.upper);
p=rec.prices(:);q=rec.shares(:);k=numel(p);
assert(min([p;q])>0 && abs(sum(p)-1)+abs(sum(q)-1)<2e-12)
X=complex(rec.V.real,rec.V.imag);
assert(max(abs(vecnorm(X)-1))<1e-12)
X=X.*sqrt(q.');
B=cost*eye(16);a=Inf;d=Inf;
for j=1:k
    v=real(diag(X'*R(:,:,j)*X));
    s=v(j);v(j)=0;
    reached=s/(cost+sum(v));
    assert(reached<rec.upper && reached>rec.lower)
    a=min(a,reached-rec.lower);
    B=B+p(j)*R(:,:,j);
end
for j=1:k
    M=U*B-p(j)*R(:,:,j);
    d=min(d,min(eig((M+M')/2)));
end
end
