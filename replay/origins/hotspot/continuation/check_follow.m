function report=check_follow()
%CHECK_FOLLOW Reconstruct all 13,666 extensions of unfinished alternations.
folder=fileparts(mfilename('fullpath'));
top=fileparts(folder);
counts=[0 0]; states=[0 0];
highest=zeros(1,7); gain=zeros(35,2);
modes={'follow','switch'};
for j=0:34
    v=jsondecode(fileread(fullfile(top,'transferred',sprintf('case-%02d.json',j))));
    key=v.methods.Alternating;
    ids=sort([key.limited(:); key.blocked(:)]);
    assert(numel(ids)==1000-key.stops)
    if isempty(ids),continue,end
    [H,G,B,~,profile]=channel_bank(['physical-' v.panel],v.index,ids(:).');
    u=profile.U;
    budget=[profile.watts profile.threshold];
    [base,ok]=admit_channels(H,u,budget);
    assert(all(ok))
    for i=1:2
        table=zeros(0,39+u);
        for k=0:ceil(numel(ids)/500)-1
            f=sprintf('case-%02d-%s-%d.csv',j,modes{i},k);
            block=readmatrix(fullfile(folder,f),'NumHeaderLines',1);
            assert(size(block,2)==39+u)
            table=[table;block]; %#ok<AGROW>
        end
        assert(all(isfinite(table),'all') && isequal(table(:,1),ids))
        assert(all(all(diff(table(:,9:12),1,2)>=-1e-9)))
        assert(all((table(:,6)==1)==(table(:,5)==0 & table(:,7)<=1e-5 & table(:,8)<=1e-5)))
        s=table(:,15:14+u).'; t=table(:,15+u:end).';
        a=price_channels(H,G,B,t,s,base,[],true,false,budget);
        r=backmap(H,G,B,t,a.power,true,budget);
        z=sum(r.rates,1).';
        old=v.raw.Alternating(ids+1);
        gap=(max(a.gs,[],1)-sum(a.gs.*s,1)).';
        angle=vecnorm(a.gp,2,1).';
        highest=max(highest,[max(abs(table(:,9)-old(:))),max(abs(table(:,12)-z)),...
          max(abs(gap-table(:,7))),max(abs(angle-table(:,8))),...
          max(abs(r.margin)),max(abs(r.power-100)),max(abs(z-a.rate(:)))]);
        counts(i)=counts(i)+numel(ids);
        states(i)=states(i)+sum(table(:,6));
        gain(j+1,i)=sum(z-old(:))/1000;
    end
end
assert(all(counts==6833) && max(highest)<2e-7)
report=struct('draws',sum(counts),'passed',states,'changes',gain,'worst',highest);
end
