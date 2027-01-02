function report=check_rounding(folder)
%CHECK_ROUNDING Physical QT controls on the 20 dB, 10 m ring.
% Rebuild the waves and check the saved states and SDP/beam certificates.
% Requires only MATLAB and the parent hotspot folder.
here=fileparts(mfilename('fullpath'));
if nargin==0,folder=here;end
root=fileparts(here);
before=path; cleanup=onCleanup(@()path(before)); %#ok<NASGU>
addpath(root,'-begin');
s=readjson(fullfile(folder,'statistics.json'));
ref=readjson(fullfile(root,'transferred','case-11.json'));
id=s.witness_ids(:).';
[H,G,B,t,par]=channel_bank('physical-4b',6,id);
tau=10^.3;
assert(par.U==6 && par.M==25 && par.watts==100 && abs(par.threshold-tau)<1e-12)
assert(par.layout==11 && par.ratio==100 && abs(par.amplitude-.28)<1e-12)
assert(s.n==1000 && s.draws_per_step==2000 && s.steps==100 && s.noise==1)
assert(s.description.watts==100 && abs(s.description.threshold-tau)<1e-12)
assert(ref.admission.admitted==s.n && isempty(ref.admission.excluded))
assert(strcmp(ref.panel,'4b') && ref.index==6 && ref.n==s.n)
paired=readtable(fullfile(folder,'paired.csv'));
method={'legacy','domain'};
r=cell(1,2);
peak=zeros(1,14);
% CSV and older reference scores are parsed independently. The latter
% have already been rounded to nine decimal places in the transfer study.
assert(isequal(paired.draw,(0:999)'))
for key={'AO20','Alternating','Joint'}
    k=key{1}; v=ref.raw.(k);
    peak(1)=max(peak(1),max(abs(paired.(k)-v(:))));
end
for j=1:2
    k=method{j};
    r{j}=readtable(fullfile(folder,[k '.csv']));
    q=r{j}; assert(isequal(q.draw,paired.draw))
    assert(all(q.minimum>=.001-1e-9) && all(q.min_margin>=-1e-8))
    assert(max([q.active_gap;q.passive_gap;q.power_error;q.root_error])<=1.001e-7)
    assert(sum(q.dropped)==s.diagnostics.(k).counts.dropped)
    for i=[20 100]
        step=num2str(i); cols=cell(1,6);
        for a=1:6,cols{a}=sprintf('u%d_%d',a,i);end
        value=paired.([k step]);
        peak(1)=max([peak(1),max(abs(q.(['rate' step])-value)),...
            max(abs(sum(q{:,cols},2)-value)),abs(mean(value)-s.methods.([k step]).mean)]);
    end
end
assert(isequal(r{1}.split,r{2}.split) && nnz(r{1}.split)==s.split)
assert(all(r{2}.dropped==0) && max(abs(r{1}.initial-r{2}.initial))<1e-8)
peak(1)=max([peak(1),max(abs(paired.domain100-paired.legacy100-paired.delta100)),...
    max(abs(paired.domain20-paired.legacy20-paired.delta20))]);
states=0;
for j=1:numel(id)
    number=id(j);at=number+1;
    z=readjson(fullfile(folder,sprintf('witness-%04d.json',number)));
    assert(z.draw==number)
    h=H(:,:,j);g=G(:,:,j);b=B(:,:,j);
    W=unpack(z.initial);
    [rate,sig,den,~,margin]=receive(h,g,b,t(:,j),W,tau);
    peak(2)=max([peak(2),max(abs(t(:,j)-z.phase(:))),abs(sum(rate)-z.level),...
        abs(min(abs(sig).^2./den)-z.minimum),abs(sum(rate)-r{1}.initial(at))]);
    peak(3)=max([peak(3),margin,abs(norm(W,'fro')^2-100)]);
    for side=1:2
        name=method{side}; rows=r{side};
        entries=z.steps.(name);
        steps=unique([1 20 100 rows.split(at)]);steps(steps==0)=[];
        assert(numel(entries)==numel(steps))
        for loc=1:numel(entries)
            y=atindex(entries,loc);
            assert(y.step==steps(loc))
            W=unpack(y.beam);
            [rate,desired,noise,A,margin]=receive(h,g,b,y.prior(:),W,tau);
            prev=unpack(y.auxiliary);
            if y.step==1
                peak(2)=max([peak(2),max(abs(prev-sig./den)),...
                    max(abs(exp(1i*t(:,j))-exp(1i*y.prior(:))))]);
            end
            peak(3)=max([peak(3),margin,abs(norm(W,'fro')^2-100)]);
            peak(4)=max([peak(4),abs(sum(rate)-y.active),abs(sum(rate)-y.rounding.incumbent)]);
            if y.rounding.rejected_first
                assert(min(rate)<1e-6 && (y.rounding.chosen>0)==(y.rounding.valid>0))
            end
            if y.rounding.valid==0,assert(y.rounding.chosen==0),end
            [obj,station,bound]=active(W,A,prev,y,desired,noise,tau);
            peak(5)=max(peak(5),abs(obj-y.active_minorant));
            peak(6)=max(peak(6),station);
            peak(7)=max(peak(7),bound);
            aux=desired./noise;
            [obj,gap,psd,diagerr]=passive(h,g,b,W,aux,y);
            peak(8)=max(peak(8),abs(obj-y.passive_minorant));
            peak(9)=max(peak(9),abs(gap-y.passive_gap));
            peak(10)=max(peak(10),psd);
            peak(11)=max(peak(11),diagerr);
            for choice=1:2
                angle=y.(method{choice});
                [rate,d,inter,~,margin]=receive(h,g,b,angle(:),W,tau);
                terms=1+2*real(conj(aux).*d)-abs(aux).^2.*inter;
                assert(all(terms>0))
                winner=[y.rounding.chosen y.rounding.log_only];
                if winner(choice)==0
                    assert(max(abs(exp(1i*angle(:))-exp(1i*y.prior(:))))<1e-8)
                elseif choice==1
                    assert(min(terms)>1-1e-5)
                end
                val=sum(log2(terms)); expected=y.rounding.surrogate+(choice-1)*y.rounding.loose;
                peak(3)=max(peak(3),margin);
                peak(12)=max([peak(12),abs(sum(rate)-y.rates(choice)),...
                    max(abs(rate-y.users(choice,:).'))]);
                peak(13)=max([peak(13),abs(val-expected),val-sum(rate),val-obj-y.passive_gap]);
                if ismember(y.step,[20 100]) && choice==side
                    value=rows.(['rate' num2str(y.step)]);
                    peak(14)=max(peak(14),abs(sum(rate)-value(at)));
                end
            end
            states=states+1;
        end
    end
end
assert(all(isfinite(peak)) && peak(1)<1e-7 && max(peak)<1e-5)
report=struct('draws',s.n,'examples',numel(id),'states',states,'errors',peak);
end

function [rate,sig,den,A,err]=receive(h,g,b,angle,W,tau)
A=[h(11:16,:)+b*diag(exp(1i*angle))*g;h(1:10,:)];
field=A*W;
sig=diag(field);
den=1+sum(abs(field-diag(sig)).^2,2);
snr=abs(sig).^2./den;
rate=log2(1+snr(1:6));
err=max(0,tau-min(snr(7:16)));
sig=sig(1:6);den=den(1:6);
end

function [val,err,curvature]=active(W,A,u,y,d,inter,tau)
terms=1+2*real(conj(u).*d)-abs(u).^2.*inter;
assert(all(terms>0))
val=sum(log2(terms));
prices=y.multipliers(:);
assert(numel(prices)==17 && all(prices>0) && y.shift>=0)
lam=prices(1:6);nu=prices(7:16);
weights=[lam.*abs(u).^2;nu];
Q=(prices(17)+y.shift)*eye(16)+A'*(weights.*A);
self=[weights(1:6);nu*(1+1/tau)];
grad=zeros(16);
grad(:,1:6)=A(1:6,:)'.*(lam.*u).';
curvature=0;
for k=1:16
    S=Q-self(k)*(A(k,:)'*A(k,:));
    grad(:,k)=grad(:,k)-S*W(:,k);
    curvature=max(curvature,-min(eig((S+S')/2)));
end
err=norm(grad,'fro');
end

function [obj,gap,curvature,residual]=passive(h,g,b,W,u,y)
F=unpack(y.factor);V=F*F';
assert(isequal(size(V),[26 26]))
residual=max(abs(diag(V)-1));
D=zeros(26);obj=0;
for k=1:6
    Z=[diag(b(k,:))*g;h(10+k,:)]*W;
    d=Z(:,k);Z(:,k)=[];
    % Each extra homogeneous coordinate is fixed to unit power.
    E=-abs(u(k))^2*(Z*Z');
    E(1:25,26)=E(1:25,26)+conj(u(k))*d(1:25);
    E(26,1:25)=E(26,1:25)+u(k)*d(1:25)';
    c=1+2*real(conj(u(k))*d(26))-abs(u(k))^2;
    term=c+real(trace(E*V));assert(term>0)
    obj=obj+log2(term);
    D=D+E/(term*log(2));
end
slack=diag(y.diagonal(:))-D;
gap=real(trace(slack*V));
curvature=max(0,-min(eig((slack+slack')/2)));
end

function W=unpack(v)
if ismatrix(v)
    assert(size(v,2)==2)
    W=complex(v(:,1),v(:,2));
else
    assert(size(v,3)==2)
    W=complex(v(:,:,1),v(:,:,2));
end
end

function z=readjson(p)
z=jsondecode(fileread(p));
end

function z=atindex(q,i)
if iscell(q),z=q{i};else,z=q(i);end
end
