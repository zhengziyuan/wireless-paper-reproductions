function result=verify_sharing()
% Recalculate the per-channel envelope from all score tables, including power
% changes. Accept a tie only if the selected source itself attains the value.
root=fileparts(mfilename('fullpath'));
config=jsondecode(fileread(fullfile(root,'run.json')));
settings=config.settings;
assert(isequal(size(settings),[450 9]));
R=nan(450,100);
E=R;
O=R;
S=nan(450,100,2);
J=S;
used=zeros(450,100);
list=dir(fullfile(root,'scores','batch-*.csv'));
for k=1:numel(list)
    file=fullfile(list(k).folder,list(k).name);
    f=fopen(file,'r');
    columns=strsplit(fgetl(f),',');
    fclose(f);
    values=readmatrix(file,'Delimiter',',','NumHeaderLines',1);
    assert(size(values,2)==numel(columns));
    id=values(:,1)+1;
    seed=values(:,2);
    index=sub2ind([450,100],id,seed);
    assert(numel(unique(index))==numel(index)&&~any(used(index)));
    used(index)=1;
    R(index)=values(:,strcmp(columns,'rate'));
    E(index)=values(:,strcmp(columns,'nmse'));
    O(index)=values(:,strcmp(columns,'overlap'));
    if ismember('signal_1',columns)
        for l=1:2
            where=index+(l-1)*45000;
            S(where)=values(:,strcmp(columns,sprintf('signal_%d',l)));
            J(where)=values(:,strcmp(columns,sprintf('interference_%d',l)));
        end
    end
end
assert(all(used(:))&&all(isfinite(R(:)))&&all(isfinite(E(:))));
pick=zeros(450,100);
list=dir(fullfile(root,'selection','source-*.csv'));
for k=1:numel(list)
    file=fullfile(list(k).folder,list(k).name);
    t=readmatrix(file,'Delimiter',',','NumHeaderLines',1);
    assert(size(t,2)==101&&~any(any(pick(t(:,1)+1,:))));
    pick(t(:,1)+1,:)=1+t(:,2:end);
end
assert(all(pick(:)>=1&pick(:)<=450&pick(:)==round(pick(:))));
% Candidate family and containment are tested independently of plan.py.
setkey=[settings(:,1:4),settings(:,8)<0,settings(:,9)];
U=zeros(size(R));
rate=U;
nmse=U;
worst=0;
power_changes=0;
for i=1:450
    weights=settings(i,6);
    eligible=find(all(setkey==setkey(i,:),2)&all(settings(:,7:8)<=settings(i,7:8),2));
    assert(ismember(i,eligible)&&all(ismember(pick(i,:),eligible)));
    candidates=R(eligible,:);
    x=settings(eligible,5)~=settings(i,5);
    if any(x)
        index=eligible(x);
        scale=10.^((settings(i,5)-settings(index,5))/10);
        d=scale.*S(index,:,:);
        q=scale.*J(index,:,:)+.001;
        assert(all(isfinite(d(:)))&&all(isfinite(q(:))));
        candidates(x,:)=sum(log2(1+d./q),3);
        power_changes=power_changes+sum(ismember(pick(i,:),index));
    end
    loss=E(eligible,:);
    value=candidates-weights*loss;
    guard=O(eligible,:);
    if any(x), guard(x,:)=guard(x,:).*scale; end
    value(guard<=1e-14)=-inf;
    [ok,source]=ismember(pick(i,:),eligible);
    assert(all(ok));
    cellid=sub2ind(size(value),source,1:100);
    U(i,:)=value(cellid);
    assert(all(isfinite(U(i,:))));
    rate(i,:)=candidates(cellid);
    nmse(i,:)=loss(cellid);
    worst=max(worst,max(abs(max(value,[],1)-U(i,:))));
    assert(min(U(i,:)-(R(i,:)-weights*E(i,:)))>=-1e-8);
end
agg=jsondecode(fileread(fullfile(root,'statistics.json')));
target=agg.means.reuse;
means=[mean(U,2),mean(rate,2),mean(nmse,2)];
assert(isequal(size(target),size(means)));
deviation=max(abs(target(:)-means(:)));
assert(worst<1e-8 && deviation<1e-8);
count=nnz(pick~=(1:450)');
assert(count==agg.stops.all.replaced&&power_changes==agg.stops.all.rescaled);
result=struct('cases',numel(U),'changed',count,'power_changes',power_changes,...
   'largest_gap',worst,'means_difference',deviation,'release',version('-release'));
fprintf('Sharing    %d states, %d changed, %d rescaled, max value gap %.3g\n',...
    numel(U),count,power_changes,worst);
end
