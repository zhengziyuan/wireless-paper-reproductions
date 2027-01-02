function report=check_cells()
%CHECK_CELLS Verify finite internal coherence and all physical downlinks.
root=fileparts(mfilename('fullpath'));
names={'flat','focus','flat-independent','focus-independent'};
maximum=zeros(1,7);
rates=zeros(7,4);
counts=zeros(7,4);
forms=zeros(7,2);
for L=1:7
    [H,G,B,~,p,law]=channel_bank('physical-9',L,0:999);
    assert(p.U==6 && p.watts==100 && abs(p.ratio-10^1.2)<1e-12)
    budget=[p.watts p.threshold];
    [base,ok]=admit_channels(H,6,budget);
    assert(all(ok))
    [flat,focus,meanPanel]=cell_response(L);
    delta=max(abs(meanPanel-law.ground),[],'all');
    forms(L,:)=[mean(abs(flat).^2,'all'),mean(abs(focus).^2,'all')];
    for k=1:4
        if mod(k,2)==1, f=flat; else, f=focus; end
        weight=1;
        if k>2, weight=1/sqrt(4000*L); end
        C=law.ground.*f+(B-law.ground).*weight;
        fname=fullfile(root,sprintf('level-%d-%s.csv',L,names{k}));
        z=readmatrix(fname,'NumHeaderLines',1);
        assert(isequal(size(z),[1000 41]) && isequal(z(:,1),(0:999)') && all(isfinite(z),'all'))
        s=z(:,11:16).';
        t=z(:,17:41).';
        a=price_channels(H,G,C,t,s,base,[],true,false,budget);
        r=backmap(H,G,C,t,a.power,true,budget);
        rate=sum(r.rates,1);
        gap=max(a.gs,[],1)-sum(a.gs.*s,1);
        phase=vecnorm(a.gp,2,1);
        maximum=max(maximum,[delta,max(abs(gap-z(:,6).')),max(abs(phase-z(:,7).')),...
            max(abs(rate-z(:,8).')),max(abs(rate-a.rate)),max(abs(r.power-100)),max(abs(r.margin))]);
        assert(all((z(:,2)==1)==(z(:,3)==0 & z(:,6)<=1e-5 & z(:,7)<=1e-5)))
        rates(L,k)=mean(rate);
        counts(L,k)=numel(rate);
    end
end
assert(max(maximum)<2e-7 && sum(counts,'all')==28000)
report=struct('draws',sum(counts,'all'),'means',rates,'efficiency',forms,'worst',maximum);
end

