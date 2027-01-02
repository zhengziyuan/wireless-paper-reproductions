function report=check_qrcontrast(folder)
%CHECK_QRCONTRAST Re-evaluate the unshifted gates and selected physical states.
% Uses base MATLAB. No optimizer, phase seed search, or figure data are needed.
base=fileparts(mfilename('fullpath'));
if nargin==0,folder=base;end
root=fileparts(base);
back=path;
cleanup=onCleanup(@()path(back)); %#ok<NASGU>
addpath(root,'-begin');
meta=readjson(fullfile(folder,'statistics.json'));
tau=10^.3;
assert(meta.n==1000 && meta.cycles==100 && meta.proposals==2000)
assert(abs(meta.description.threshold-tau)<1e-12 && meta.description.watts==100)
id=meta.witness_ids(:).';
[H,G,B,t,profile]=channel_bank('physical-4b',6,id);
assert(profile.layout==11 && profile.U==6 && profile.M==25 && profile.ratio==100)
assert(abs(profile.amplitude-.28)<1e-12 && profile.watts==100 && abs(profile.threshold-tau)<1e-12)
paired=readtable(fullfile(folder,'paired.csv'));
new={readtable(fullfile(folder,'strict.csv')),readtable(fullfile(folder,'domain.csv'))};
assert(isequal(paired.draw,(0:999)') && isequal(new{1}.draw,paired.draw,new{2}.draw))
assert(isequal(paired.split,new{1}.split,new{2}.split) && nnz(paired.split)==meta.split)
assert(meta.solved==100000+sum(100-paired.split(paired.split>0)))
assert(meta.sampled==2000*meta.solved)
reference=readtable(fullfile(root,'rounding','paired.csv'));
assert(isequal(reference.draw,paired.draw))
assert(max(abs(paired.affine_domain100-reference.domain100))<1e-9)
assert(max(abs(paired.affine_strict100-reference.legacy100))<1e-9)
assert(max(abs(paired.AO100-reference.Alternating))<1e-9)
assert(max(abs(paired.Joint600-reference.Joint))<1e-9)
names={'strict','domain'};
peaks=zeros(1,13);
for j=1:2
    r=new{j};
    assert(all(r.minimum>=.001-1e-9) && all(r.eligible+r.invalid<=200000))
    assert(max([r.shortfall; r.root_error; r.active_gap; r.passive_gap; r.power_error])<=1.001e-7)
    for step=[20 100]
        rate=r.(sprintf('rate%d',step));
        ru=zeros(1000,6);
        for k=1:6,ru(:,k)=r.(sprintf('u%d_%d',k,step));end
        peaks(1)=max([peaks(1);abs(sum(ru,2)-rate);abs(rate-paired.(sprintf('%s%d',names{j},step)))]);
    end
end
assert(all(new{2}.drop==0))
portfolio=readtable(fullfile(folder,'portfolio.csv'));
assert(isequal(portfolio.draw,paired.draw))
stable=readtable(fullfile(folder,'rescaled.csv'));
extra=readtable(fullfile(folder,'rescaled-audit.csv'));
assert(isequal(stable.draw,paired.draw, (0:999)'))
assert(isequal(stable.draw(stable.replayed==1),extra.draw))
assert(isequal(extra.draw,paired.draw(paired.split>0 | new{1}.rejected>0)))
assert(height(extra)==meta.underflow.replayed)
for n=[20,100]
    k=sprintf('rate%d',n);
    v=stable.(k);
    original=new{1}.(k);
    assert(max(abs(v-paired.(sprintf('scaled%d',n))))<1e-9)
    assert(max(abs(v(~stable.replayed)-original(~stable.replayed)))<1e-9)
    made=zeros(1000,6);
    for j=1:6,made(:,j)=stable.(sprintf('u%d_%d',j,n));end
    assert(max(abs(sum(made,2)-v))<1e-8)
end
raw=[paired.affine_domain100,paired.AO100,paired.Joint600,paired.strict100,paired.domain100,paired.affine_strict100,paired.scaled100];
assert(max(abs(portfolio.scaled_three_rate-max(raw(:,[2 3 7]),[],2)))<1e-9)
assert(max(abs(portfolio.prior_three_rate-max(raw(:,1:3),[],2)))<1e-9)
assert(max(abs(portfolio.strict_three_rate-max(raw(:,[2 3 4]),[],2)))<1e-9)
assert(max(abs(portfolio.domain_three_rate-max(raw(:,[2 3 5]),[],2)))<1e-9)
assert(max(abs(portfolio.direct_four_rate-max(raw(:,2:5),[],2)))<1e-9)
assert(max(abs(portfolio.complete_rate-max(raw,[],2)))<1e-9)
vr=portfolio{:,{'u1','u2','u3','u4','u5','u6'}};
assert(max(abs(sum(vr,2)-portfolio.complete_rate))<1e-8)
assert(isequal(sum(vr<1e-7,2),portfolio.complete_silent))
archive=readtable(fullfile(folder,'precedent.csv'));
archive_count=0;
counter=0;
weak=0;
for j=1:numel(id)
    h=H(:,:,j);g=G(:,:,j);b=B(:,:,j);
    if ismember(id(j),[0 973])
        past=readjson(fullfile(root,'rounding',sprintf('witness-%04d.json',id(j))));
        keys={'prior','legacy','domain'};
        for k=1:numel(past.steps.legacy)
            p=getrow(past.steps.legacy,k);
            W=unpack(p.beam);
            [s,D]=receive(h,g,b,p.prior,W);
            a=s./D;
            idx=find(archive.draw==id(j) & archive.cycle==p.step);
            assert(numel(idx)==3)
            for c=1:3
                [s,D,r]=receive(h,g,b,p.(keys{c}),W);
                q=unshifted(s,D,a);
                zi=archive.min_b(idx(c));
                peaks(2)=max(peaks(2),abs(sum(r)-archive.rate(idx(c))));
                peaks(3)=max(peaks(3),abs(min(q)-zi)/max(abs(zi),1e-280));
                assert((min(q)>0)==(zi>0))
                archive_count=archive_count+1;
                if c==1 && p.rounding.rejected_first && min(q)>0
                    weak=weak+1;
                end
            end
        end
    end
    rec=readjson(fullfile(folder,sprintf('witness-%04d.json',id(j))));
    assert(rec.draw==id(j))
    wi=unpack(rec.initial);
    [~,~,r,slack]=receive(h,g,b,t(:,j),wi);
    assert(slack>=-1e-6 && abs(sum(r)-new{1}.initial(id(j)+1))<1e-6)
    for m=1:2
        data=rec.steps.(names{m});
        for k=1:numel(data)
            p=getrow(data,k);
            counter=counter+1;
            W=unpack(p.beam);
            [s,D,r,slack,A]=receive(h,g,b,p.prior,W);
            a=s./D;
            peaks(4)=max([peaks(4),abs(sum(r)-p.active),abs(norm(W,'fro')^2-100),max(0,-slack)]);
            b0=unshifted(s,D,a);
            peaks(5)=max(peaks(5),max(abs(p.b(1,:).'-b0)));
            peaks(6)=max(peaks(6),abs(sum(log1p(b0))/log(2)-p.scores(1)));
            % Active objective at the incoming auxiliary and its multipliers.
            prev=unpack(p.auxiliary);
            actual=sum(log1p(unshifted(s,D,prev)))/log(2);
            peaks(7)=max(peaks(7),abs(actual-p.active_objective));
            peaks(8)=max(peaks(8),active_residual(A,W,prev,p.multipliers(:),tau));
            [obj,err]=check_lift(h,g,b,W,a,p);
            peaks(9)=max([peaks(9),abs(obj-p.passive_objective),err]);
            for branch=1:2
                [s,D,r,slack]=receive(h,g,b,p.angles(branch,:),W);
                v=unshifted(s,D,a);
                assert(all(v>-1))
                score=sum(log1p(v))/log(2);
                sr=p.b(branch+1,:).';
                rel=abs(v-sr)./max(abs(sr),1e-280);
                peaks(10)=max([peaks(10);rel]);
                peaks(11)=max([peaks(11);abs(r-p.users(branch,:).');max(0,-slack)]);
                peaks(12)=max([peaks(12),abs(score-p.scores(branch+1)),score-sum(r)]);
                if p.choices(branch)==0
                    assert(max(abs(exp(1i*p.prior(:))-exp(1i*p.angles(branch,:).')))<1e-8)
                elseif branch==1
                    assert(min(v)>0 && min(sr)>0)
                end
                if m==branch && ismember(p.cycle,[20,100])
                    full=new{branch}.(sprintf('rate%d',p.cycle));
                    peaks(13)=max(peaks(13),abs(sum(r)-full(id(j)+1)));
                end
            end
        end
    end
end
% An auxiliary can be nonzero even when products underflow to zero.
w=readjson(fullfile(folder,'underflow.json'));
[ha,ga,ba]=channel_bank('physical-4b',6,w.draw);
[s,D,~,slack]=receive(ha,ga,ba,w.angles,unpack(w.beam));
s=s(w.user);D=D(w.user);
z=s/D;
magnitude=hypot(real(z),imag(z));
signal=hypot(real(s),imag(s));
eta=2*real(conj(z/magnitude)*s)-magnitude*D;
logb=2*log10(signal)-log10(D);
assert(w.original==0 && slack>=-1e-6 && eta>0 && logb<-326)
assert(abs(logb-w.log10_b)<1e-6 && abs(eta/w.rescaled-1)<1e-5)
assert(archive_count==height(archive) && weak>=2)
% A separate, deliberately selected real example of a negative valid term.
q=readjson(fullfile(folder,'decision.json'));
assert(q.draw==76 && paired.split(q.draw+1)==q.cycle)
p=q.state;
assert(numel(q.minimum)==2001 && all(q.minimum>-1))
assert(q.minimum(1)>0 && all(q.minimum(2:end)<0))
[~,best]=max(q.scores(:));
assert(p.choices(1)==0 && best-1==p.choices(2) && best>1)
[hd,gd,bd]=channel_bank('physical-4b',6,q.draw);
W=unpack(p.beam);
[s,D]=receive(hd,gd,bd,p.prior,W);
a=s./D;
for j=1:2
    [s,D,r,slack]=receive(hd,gd,bd,p.angles(j,:),W);
    v=unshifted(s,D,a);
    assert((min(v)>0)==(j==1) && min(v)>-1 && slack>=-1e-6)
    assert(abs(min(v)-q.minimum(1+p.choices(j)))<1e-6)
    assert(abs(sum(r)-q.physical(j))<1e-6 && abs(sum(log1p(v))/log(2)-p.scores(j+1))<1e-6)
end
assert(all(isfinite(peaks)) && peaks(1)<1e-8 && max(peaks([2,4:9,11:13]))<1e-5)
assert(max(peaks([3 10]))<1e-4)
report=struct('draws',1000,'snapshots',counter,'examples',numel(id),...
    'archive_choices',archive_count,'negative_example',q.draw,'underflow_log10',logb,'weak_incumbents',weak,'peak_errors',peaks);
end

function [s,D,r,margin,A]=receive(h,g,b,angle,W)
rows=h(11:16,:)+b*diag(exp(1i*angle(:)))*g;
A=[rows;h(1:10,:)];
Y=A*W;
s=diag(Y);
Y(1:17:end)=0;
D=1+sum(abs(Y).^2,2);
gamma=abs(s).^2./D;
margin=min(gamma(7:16))-10^.3;
r=log1p(gamma(1:6))/log(2);
s=s(1:6);
D=D(1:6);
end

function value=unshifted(s,D,a)
value=2*real(conj(a).*s)-abs(a).^2.*D;
end

function value=active_residual(A,W,a,y,tau)
assert(numel(y)==17 && all(y>0))
q=[y(1:6).*abs(a).^2;y(7:16)];
C=y(17)*eye(16)+A'*(q.*A);
G=C*W;
own=[q(1:6);q(7:16)*(1+1/tau)];
G=G-A'.*(own.*diag(A*W)).';
G(:,1:6)=G(:,1:6)-A(1:6,:)'.*(y(1:6).*a).';
value=norm(G,'fro');
end

function [obj,err]=check_lift(h,g,b,W,a,p)
L=unpack(p.factor);
V=L*L';
obj=0;
F=zeros(26);
for k=1:6
    Z=[b(k,:).'.*g;h(k+10,:)]*W;
    z=Z(:,k);
    Z(:,k)=[];
    R=-abs(a(k))^2*(Z*Z');
    R(:,26)=R(:,26)+conj(a(k))*z;
    R(26,:)=R(26,:)+a(k)*z';
    value=real(trace(R*V))-abs(a(k))^2;
    assert(value>-1)
    obj=obj+log1p(value)/log(2);
    % R includes the desired direct term in the last diagonal entry.
    R(26,26)=R(26,26)-2*real(conj(a(k))*z(26));
    F=F+R/((1+value)*log(2));
end
slack=diag(p.diagonal(:))-F;
err=max([max(abs(diag(V)-1)),abs(real(trace(slack*V))-p.passive_gap),...
         -min(eig((slack+slack')/2))]);
end

function v=unpack(z)
if ismatrix(z)
    v=complex(z(:,1),z(:,2));
else
    v=complex(z(:,:,1),z(:,:,2));
end
end

function x=readjson(f)
x=jsondecode(fileread(f));
end

function q=getrow(x,i)
if iscell(x),q=x{i};else,q=x(i);end
end
