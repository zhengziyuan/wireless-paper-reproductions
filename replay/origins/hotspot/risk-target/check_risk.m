function report=check_risk(folder)
%CHECK_RISK Independent count-law probabilities, watts, moments and paired rates.
% Source directions come from the original schedules, never the new power tables.
base=fileparts(mfilename('fullpath'));
if nargin==0,folder=base;end
parent=fileparts(base);
previous=path;
cleanup=onCleanup(@()path(previous)); %#ok<NASGU>
addpath(parent,'-begin');
F=readtable(fullfile(folder,'frames.csv'),'TextType','string');
levels=["goal","limit"];
limits=[.0999,.10];
for a=1:2
    A(a).slots=readtable(fullfile(folder,levels(a)+"-slots.csv"),'TextType','string'); %#ok<AGROW>
    A(a).links=readtable(fullfile(folder,levels(a)+"-links.csv"),'TextType','string'); %#ok<AGROW>
end
policies=["Individual","Frame"]; dirs=["reliability","frame-risk"];
methods=["NoRIS","TwoStage","AO"];
tags=["old","goal_lo","goal_hi","limit_lo","limit_hi"];
panels=["0db","4a","4b"];
assert(height(F)==108);
contacts=0; groups=0; frames=0;
eP=0; eF=0; eM=0; eRate=0; eTest=0; tail=0; loGap=1; hiGap=1;
minBudget=Inf; minMoment=Inf;
baseline=zeros(108,2);
for scene=0:17
    u=mod(scene,6)+1; k=16-u;
    [H,G,B,~,cfg,law]=channel_bank(char("physical-"+panels(1+floor(scene/6))),u,0:999);
    assert(cfg.watts==100 && abs(cfg.threshold-10^.3)<1e-13 && cfg.U==u)
    for g=1:2
        src=fullfile(parent,dirs(g),sprintf('design-%02d.json',scene));
        q=jsondecode(fileread(src));
        rule=policies(g);
        n=numel(q.slots);
        mult=1;
        if g==2,mult=k;end
        assert(q.scene==scene && q.db==10*floor(scene/6) && q.U==u && abs(q.chance-.0999/mult)<1e-14)
        for method=methods
            z=selectkey(F,scene,rule,method);
            assert(height(z)==1 && z.slots==n && z.K==k && z.draws==1000 && z.db==q.db && z.U==u)
            frames=frames+1;
            C=zeros(k,5); R=zeros(1000,5); watts=zeros(n,5); seen=zeros(k,1);
            for a=1:2
                A(a).s=selectkey(A(a).slots,scene,rule,method);
                A(a).l=selectkey(A(a).links,scene,rule,method);
                assert(height(A(a).s)==n && height(A(a).l)==k)
            end
            for t=1:n
                item=pick(q.trials,q.slots(t)+1);
                choice=item.attempts.(method);
                assert(choice.solved)
                users=item.active(:)+1;
                assert(numel(unique(users))==numel(users) && all(users<=k & users>=1))
                seen(users)=seen(users)+1;
                groups=groups+1;
                contacts=contacts+numel(users);
                name=q.source{item.source+1};
                assert(~isempty(regexp(name,'^(frames/slot|common-fields/field)-[0-9][0-9]\.json$','once')))
                original=jsondecode(fileread(fullfile(parent,name)));
                assert(original.db==q.db && original.U==u && abs(original.target-cfg.threshold)<1e-14)
                if isfield(original,'active'),assert(all(ismember(users-1,original.active))),end
                v=original.designs.(method);
                W=complex(v.W.real,v.W.imag);
                V=zeros(16);
                V(:,users)=W(:,users)./vecnorm(W(:,users));
                V(:,k+1:end)=W(:,k+1:end)/norm(W(:,k+1:end),'fro');
                field=H(k+1:end,:,:);
                if method~="NoRIS"
                    phase=complex(v.phase.real,v.phase.imag);
                    assert(numel(phase)==25 && max(abs(abs(phase)-1))<1e-9)
                    field=field+pagemtimes(B.*phase(:).',G);
                end
                powers=choice.p(:);
                cdf=choice.miss(:);
                M=choice.moments(:);
                means=NaN(1,5);
                for a=1:2
                    s=A(a).s(A(a).s.slot==t-1,:);
                    l=A(a).l(A(a).l.slot==t-1,:);
                    assert(height(s)==1 && s.source==item.source && s.trial==q.slots(t))
                    assert(s.active==numel(users) && isequal(l.user+1,users))
                    assert(all(l.source==s.source & l.trial==s.trial & l.U==u & l.db==q.db))
                    assert(abs(s.eps-limits(a)/mult)<1e-14 && max(abs(l.eps-s.eps))<1e-14)
                    assert(max(abs([l.P_old;s.H_old]-choice.p(:)))<1e-11)
                    assert(max(abs(l.F_old-choice.miss(:)))<2e-10)
                    assert(max(abs(l.moment_old-choice.moments(:)))<1e-8)
                    assert(s.H_hi>s.H_lo && abs((s.H_hi-s.H_lo)-s.H_width)<1e-11)
                    powers(:,2*a:2*a+1)=[l.P_lo,l.P_hi;s.H_lo,s.H_hi];
                    cdf(:,2*a:2*a+1)=[l.F_lo,l.F_hi];
                    M(:,2*a:2*a+1)=[l.moment_lo,l.moment_hi];
                    means(2*a:2*a+1)=[s.mean_lo,s.mean_hi];
                    means(1)=s.mean_old;
                    assert(max(l.F_lo)<s.eps-2e-10 && min(l.F_hi)>s.eps+2e-10)
                    assert(s.watts_lo<100 && s.watts_hi>100)
                end
                assert(all(powers(:)>0) && powers(end,3)<powers(end,4))
                individual=zeros(u,1000,5);
                for mode=1:5
                    p=powers(:,mode);
                    X=V;
                    X(:,users)=X(:,users).*sqrt(p(1:end-1)).';
                    X(:,k+1:end)=X(:,k+1:end)*sqrt(p(end));
                    w=sum(abs(X(:)).^2);
                    eP=max(eP,abs(w-sum(p)));
                    watts(t,mode)=p(end);
                    if mode>1
                        a=floor(mode/2);
                        side=2*mod(mode,2)-1;
                        minBudget=min(minBudget,side*(w-100));
                        assert(side*(w-100)>1.5e-10)
                        s=A(a).s(A(a).s.slot==t-1,:);
                        ref=[s.watts_lo,s.watts_hi];
                        eP=max(eP,abs(w-ref(mod(mode,2)+1)));
                    else
                        assert(abs(w-100)<1e-7)
                    end
                    for j=1:numel(users)
                        i=users(j); mu=law.mean(i,:); var=law.variance(i,:);
                        others=[1:i-1 i+1:16];
                        [value,trunc]=count_cdf(X(:,i),X(:,others),mu,var,cfg.threshold);
                        tail=max(tail,trunc);
                        C(i,mode)=value;
                        v2=abs(mu*X).^2+var*abs(X).^2;
                        moment=v2(i)/(1+sum(v2(others)));
                        eF=max(eF,abs(value-cdf(j,mode)));
                        eM=max(eM,abs(moment-M(j,mode)));
                        if mode==1
                            assert(value<.10/mult && moment>cfg.threshold)
                        elseif side<0
                            assert(moment>cfg.threshold && value<limits(a)/mult-1.5e-10)
                            minMoment=min(minMoment,moment);
                            loGap=min(loGap,limits(a)/mult-value);
                        else
                            assert(value>limits(a)/mult+1.5e-10)
                            hiGap=min(hiGap,value-limits(a)/mult);
                        end
                    end
                    gains=abs(pagemtimes(field,X)).^2;
                    for j=1:u
                        i=k+j;
                        signal=reshape(gains(j,i,:),1,[]);
                        interf=reshape(sum(gains(j,[1:i-1 i+1:16],:),2),1,[]);
                        individual(j,:,mode)=log2(1+signal./(1+interf));
                    end
                    rate=sum(individual(:,:,mode),1).';
                    R(:,mode)=R(:,mode)+rate/n;
                    eRate=max(eRate,abs(means(mode)-mean(rate)));
                end
                for a=1:2
                    assert(all(individual(:,:,2*a)<=individual(:,:,2*a+1)+1e-10,'all'))
                end
            end
            assert(all(seen==1))
            assert(max(abs(R(:,1)-q.rates.(method).samples(:)))<1e-7)
            for j=1:5
                tag=tags(j);
                eP=max(eP,abs(mean(watts(:,j))-z.(tag+"_H")));
                eRate=max([eRate,abs(mean(R(:,j))-z.(tag+"_rate")),...
                    abs(std(R(:,j))/sqrt(1000)-z.(tag+"_se"))]);
                eTest=max([eTest,abs(max(C(:,j))-z.(tag+"_max")),...
                    abs(sum(C(:,j))-z.(tag+"_sum")),abs(1-prod(1-C(:,j))-z.(tag+"_any"))]);
                if ismember(j,[1 2 4])
                    test=max(C(:,j));
                    if g==2,test=sum(C(:,j));end
                    if j==1
                        assert(test<.10)
                        expected=z.old_test;
                        baseline(frames,:)=[test,max(C(:,1))];
                    elseif j==2
                        assert(test<.0999)
                        expected=z.goal_test;
                    else
                        assert(test<.10)
                        expected=z.limit_test;
                    end
                    eTest=max(eTest,abs(test-expected));
                end
            end
            D=R(:,2)-R(:,1); E=R(:,4)-R(:,2);
            eRate=max([eRate,abs(mean(D)-z.goal_minus_old),abs(std(D)/sqrt(1000)-z.goal_minus_old_se),...
                abs(mean(E)-z.limit_minus_goal),abs(std(E)/sqrt(1000)-z.limit_minus_goal_se),...
                abs(mean(R(:,4)-R(:,3))-z.gain_lb),abs(mean(R(:,5)-R(:,2))-z.gain_ub)]);
        end
    end
end
for a=1:2
    assert(height(A(a).slots)==groups && height(A(a).links)==contacts)
end
assert(frames==108 && contacts==1350 && tail<1e-14)
assert(eP<1e-10 && eF<2e-11 && eM<1e-8 && eRate<1e-9 && eTest<3e-10)
report=struct('policies',frames,'slots',groups,'users',contacts,'count_evaluations',5*contacts,...
    'max_power_error',eP,'max_CDF_error',eF,'max_moment_error',eM,'max_rate_error',eRate,...
    'max_risk_error',eTest,'max_Poisson_tail',tail,'min_feasible_margin',loGap,...
    'min_upper_margin',hiGap,'min_power_margin',minBudget,'min_feasible_moment',minMoment,...
    'old_test_and_max_in_frame_order',baseline);
end

function v=pick(bank,i)
if iscell(bank),v=bank{i};else,v=bank(i);end
end

function x=selectkey(data,scene,rule,method)
x=data(data.scene==scene & data.rule==rule & data.method==method,:);
end
