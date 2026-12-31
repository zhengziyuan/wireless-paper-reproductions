function out=review_transfers()
% Check every transferred score and the first selected channel in each
% nonempty target, using the sibling Cartesian field and derivative code.
% Counts and metadata below refer to the published, frozen selection.
home=fileparts(mfilename('fullpath'));
base=fullfile(fileparts(home),'isac');
addpath(base,'-begin');
run=jsondecode(fileread(fullfile(base,'run.json')));
cfg=run.settings;
assert(isequal(size(cfg),[450 9]));
pick=zeros(450,100);
files=dir(fullfile(base,'selection','source-*.csv'));
for j=1:numel(files)
    row=readmatrix(fullfile(files(j).folder,files(j).name),'Delimiter',',','NumHeaderLines',1);
    assert(size(row,2)==101&&~any(any(pick(row(:,1)+1,:))));
    pick(row(:,1)+1,:)=row(:,2:end)+1;
end
assert(all(pick(:)>=1&pick(:)<=450));
mask=pick(1:390,:)~=(1:390)';
assert(nnz(mask)==16210&&nnz(any(mask,2))==366);
[scoreError,count,stopped,rescan]=reconcile(base,home,cfg,pick,mask,run.profile.joint);
pack.keys={'seed','rate','nmse','utility','inv','overlap','power_error',...
           'modulus','box','w_residual','phase_residual','rotation_residual'};
pack.jobs={};
seen=false(390,1);
scaling=0;
list=dir(fullfile(home,'examples','sample-*.json'));
for k=1:numel(list)
    samples=jsondecode(fileread(fullfile(list(k).folder,list(k).name)));
    for j=1:numel(samples)
        q=samples(j);
        i=q.id+1;
        assert(~seen(i)&&find(mask(i,:),1)==q.seed&&pick(i,q.seed)==q.source+1);
        seen(i)=true;
        a=cfg(i,:);
        b=cfg(q.source+1,:);
        assert(all(a([1:4,9])==b([1:4,9]))&&all(a(7:8)>=b(7:8))&&(a(8)<0)==(b(8)<0));
        factor=10^((a(5)-b(5))/20);
        scaling=max(scaling,max(abs(q.before.beam(:)-factor*q.original_beam(:))));
        assert(abs(sum(q.original_beam(:).^2)-10^((b(5)-30)/10))<1e-10);
        assert(all(abs(q.before.angles(:))<=repelem(max(0,b(7:8)),3)'*(pi/180)+1e-12));
        for h=1:2
            if h==1, x=q.before; else, x=q.after; end
            s.id=q.id+1000*(h+1);
            s.config=a;
            m=a(1)*a(2); users=a(3);
            w=reshape(x.beam(1,:)+1i*x.beam(2,:),m+users,m).';
            s.w=reshape(w,1,m,m+users);
            s.phase=x.phase(1,:)+1i*x.phase(2,:);
            s.angle=x.angles(:)';
            s.records=x.scores(:)';
            assert(s.records(1)==q.seed&&numel(s.records)==numel(pack.keys));
            pack.jobs{end+1}=s; %#ok<AGROW>
        end
    end
end
assert(isequal(seen,any(mask,2))&&scaling<1e-11);
evidence=verify_states({pack});
assert(evidence.count==2*nnz(seen)&&evidence.checked==evidence.count);
out=struct('count',count,'stops',stopped,'transfer_error',scoreError,...
           'scaling_error',scaling,'states',evidence.count,'peak',evidence.peak,'rescan',rescan,...
           'release',version('-release'));
fprintf('Verified %d transfers, %d objective stops and %d representative states.\n',...
        out.count,out.stops,out.states);
end


function [delta,count,stopped,rescan]=reconcile(base,home,cfg,pick,mask,method)
% Reconstruct the received design from independent source statistics.
% All indices are one-based here, even though configuration IDs start at 0.
list=dir(fullfile(base,'scores','batch-*.csv'));
archive=nan(45000,8);
for j=1:numel(list)
    p=fullfile(list(j).folder,list(j).name);
    z=readtable(p,'Delimiter',',','ReadVariableNames',true);
    loc=sub2ind([450,100],z.id+1,z.seed);
    assert(numel(loc)==numel(unique(loc))&&all(isnan(archive(loc,1))));
    archive(loc,1:4)=[z.rate,z.nmse,z.overlap,z.joint_stop];
    if ismember('signal_1',z.Properties.VariableNames)
        archive(loc,5:8)=[z.signal_1,z.signal_2,z.interference_1,z.interference_2];
    end
end
assert(all(all(isfinite(archive(:,1:4)))));
before=archive(:,1)-repmat(cfg(:,6),100,1).*archive(:,2);
after=before;
inRate=archive(:,1);
inLoss=archive(:,2);
outRate=nan(390,100);
outLoss=outRate;
outOverlap=outRate;
seen=false(390,100);
count=0;
stopped=0;
delta=0;
list=dir(fullfile(home,'scores','changes-*.csv'));
for j=1:numel(list)
    z=readtable(fullfile(list(j).folder,list(j).name),'Delimiter',',','ReadVariableNames',true);
    assert(all(all(isfinite(z{:,:}))));
    i=z.id+1;
    s=z.source+1;
    dest=sub2ind([390,100],i,z.seed);
    full=sub2ind([450,100],i,z.seed);
    src=sub2ind([450,100],s,z.seed);
    assert(all(mask(dest))&&numel(unique(dest))==height(z)&&~any(seen(dest)));
    seen(dest)=true;
    count=count+height(z);
    assert(all(pick(full)==s)&&all(s~=i));
    a=cfg(i,:);
    b=cfg(s,:);
    assert(all(all(a(:,[1:4,9])==b(:,[1:4,9])))&&all(all(a(:,7:8)>=b(:,7:8))));
    assert(all((a(:,8)<0)==(b(:,8)<0)));
    assert(all((a(:,5)~=b(:,5))==z.power_change)&&all((a(:,6)~=b(:,6))==z.weight_change));
    assert(all(any(a(:,7:8)~=b(:,7:8),2)==z.range_change));
    rho=a(:,6);
    ratio=10.^((a(:,5)-b(:,5))/10);
    rate=archive(src,1);
    y=find(ratio~=1);
    if ~isempty(y)
        sig=ratio(y).*archive(src(y),5:6);
        noise=.001+ratio(y).*archive(src(y),7:8);
        rate(y)=sum(log2(1+sig./noise),2);
    end
    loss=archive(src,2);
    assert(all(isfinite(rate))&&all(z.source_stop==archive(src,4)));
    U=rate-rho.*loss;
    first=[before(full),rate,loss,U,ratio.*archive(src,3)];
    obs=[z.independent,z.before_rate,z.before_nmse,z.before_utility,z.before_overlap];
    delta=max(delta,max(max(abs(first-obs)./max(1,abs(first)))));
    last=z.after_rate-rho.*z.after_nmse;
    delta=max(delta,max(abs(last-z.after_utility)));
    assert(all(z.before_utility>=z.independent-1e-8)&&all(z.after_utility>=z.before_utility-1e-12));
    assert(all(z.retained==(z.attempt_delta<0)));
    assert(all(abs(z.after_utility-z.before_utility-max(0,z.attempt_delta))<1e-8));
    assert(all(z.before_overlap>1e-14&z.after_overlap>1e-14&z.before_inv>0&z.after_inv>0));
    err=[z.before_power_error,z.before_modulus,z.before_box,...
         z.after_power_error,z.after_modulus,z.after_box];
    assert(max(abs(err(:)))<1e-9);
    assert(all(z.stop==0|z.stop==1)&&all(z.steps>=1&z.steps<=method.steps));
    assert(all(z.calls<=z.steps*method.line));
    ok=z.stop==1;
    assert(all(z.small(ok)>=method.window&z.steps(ok)>=method.min_steps&z.last(ok)<method.relative));
    assert(all(z.steps(~ok)==method.steps|z.misses(~ok)>=3));
    stopped=stopped+nnz(ok);
    before(full)=U;
    inRate(full)=rate;
    inLoss(full)=loss;
    after(full)=last;
    outRate(dest)=z.after_rate;
    outLoss(dest)=z.after_nmse;
    outOverlap(dest)=z.after_overlap;
end
assert(isequal(mask,seen)&&count==nnz(mask));
rows=readtable(fullfile(home,'settings.csv'),'Delimiter',',','ReadVariableNames',true);
assert(isequal(rows.id,(0:389)')&&all(rows.transfers==sum(mask,2))&&sum(rows.stops)==stopped);
mean0=mean(reshape(before,450,100),2);
mean1=mean(reshape(after,450,100),2);
delta=max([delta;abs(rows.inherited_utility-mean0(1:390));...
           abs(rows.refined_utility-mean1(1:390))]);
assert(delta<1e-8);
x=reshape(inRate,450,100);
y=reshape(inLoss,450,100);
rescan=witnesses(home,cfg(1:390,:),pick(1:390,:),x(1:390,:),y(1:390,:),...
                 outRate,outLoss,outOverlap);
end


function result=witnesses(home,cfg,pick,rate0,loss0,rate1,loss1,overlap1)
% Independently evaluate the finite score comparison with compatible
% settings, including the same thermal noise under power changes.
S=nan(390,100,2);
I=S;
files=dir(fullfile(home,'signals','powers-*.csv'));
for j=1:numel(files)
    path=fullfile(files(j).folder,files(j).name);
    z=readtable(path,'Delimiter',',','ReadVariableNames',true);
    idx=sub2ind([390,100],z.id+1,z.seed);
    assert(numel(unique(idx))==height(z)&&all(isnan(S(idx))));
    assert(all(all(isfinite(z{:,:})))&&min(min(z{:,3:end}))>=0);
    S(idx)=z.signal_1; S(idx+39000)=z.signal_2;
    I(idx)=z.interference_1; I(idx+39000)=z.interference_2;
end
need=isfinite(rate1)&all(cfg(:,1:3)==[2 2 2],2);
local=sum(log2(1+S./(.001+I)),3);
assert(isequal(need,isfinite(local))&&max(abs(local(need)-rate1(need)))<1e-8);
w=readmatrix(fullfile(home,'rescan-sources.csv'),'NumHeaderLines',1,'Delimiter',',');
assert(isequal(size(w),[390,101])&&isequal(w(:,1),(0:389)'));
w=w(:,2:end)+1;
family=[cfg(:,1:4),cfg(:,8)<0,cfg(:,9)];
means=zeros(390,3);
peak=0;
checks=0;
for i=1:390
    ok=find(all(family==family(i,:),2)&all(cfg(:,7:8)<=cfg(i,7:8),2));
    scale=10.^((cfg(i,5)-cfg(ok,5))/10);
    R=rate1(ok,:);
    E=loss1(ok,:);
    checks=checks+nnz(isfinite(R));
    changed=find(scale~=1);
    if ~isempty(changed)
        sig=scale(changed).*S(ok(changed),:,:);
        den=.001+scale(changed).*I(ok(changed),:,:);
        R(changed,:)=sum(log2(1+sig./den),3);
    end
    U=R-cfg(i,6)*E;
    valid=isfinite(U)&(scale.*overlap1(ok,:)>1e-14);
    U(~valid)=-inf;
    keep=w(i,:)<=390;
    assert(all(w(i,keep)==pick(i,keep)));
    rx=rate0(i,:);
    ex=loss0(i,:);
    best=max(rx-cfg(i,6)*ex,max(U,[],1));
    if ~all(keep)
        steps=find(~keep);
        [okid,where]=ismember(w(i,steps)-1000,ok);
        assert(all(okid));
        loc=sub2ind(size(U),where,steps);
        assert(all(valid(loc)));
        rx(steps)=R(loc);
        ex(steps)=E(loc);
    end
    ux=rx-cfg(i,6)*ex;
    assert(all(isfinite(ux)));
    peak=max(peak,max(abs(best-ux)));
    means(i,:)=[mean(ux),mean(rx),mean(ex)];
end
out=readtable(fullfile(home,'rescan-settings.csv'),'Delimiter',',','ReadVariableNames',true);
assert(isequal(out.id,(0:389)'));
spread=max(max(abs(means-[out.utility,out.rate,out.nmse])));
facts=jsondecode(fileread(fullfile(home,'rescan.json')));
assert(peak<1e-8&&spread<1e-8&&checks==facts.comparisons);
result=struct('checks',checks,'maximum_gap',peak,'mean_error',spread,...
              'states',numel(w),'signals',nnz(need));
end
