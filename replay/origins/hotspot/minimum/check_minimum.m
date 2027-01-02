function report=check_minimum()
%CHECK_MINIMUM All 4,000 physical downlinks with per-user service constraints.
here=fileparts(mfilename('fullpath'));
[H,G,B,~,p]=channel_bank('physical-4b',6,0:999);
assert(abs(p.threshold-10^.3)<1e-12 && p.watts==100 && p.U==6)
floor=[.25 .5 1 1.5];
counts=zeros(1,4);mins=inf(1,4);sums=zeros(1,4);errors=zeros(1,5);
for j=1:numel(floor)
    for k=0:1
        name=fullfile(here,sprintf('floor-%d-%d.json',j-1,k));
        z=jsondecode(fileread(name));
        assert(z.index==j-1 && z.floor==floor(j) && z.first==k*500 && z.stop==z.first+500)
        m=z.first+1:z.stop;
        prices=z.prices.';
        rates=z.rates.';
        w=z.weights.';
        assert(min(prices,[],'all')>0 && min(w,[],'all')>=0)
        assert(max(abs(sum(w,1)-1))<1e-12 && max(abs(sum(prices,1)-p.watts))<1e-8)
        r=backmap(H(:,:,m),G(:,:,m),B(:,:,m),z.theta.',prices,true,[p.watts p.threshold]);
        q=2^z.floor-1;
        gamma=2.^r.rates-1;
        slack=prices(11:end,:).*(1-q./gamma);
        assert(min(sum(slack))>0)
        recovered=slack./sum(slack,1);
        errors=max(errors,[max(abs(r.rates-rates),[],'all'),max(abs(r.power-p.watts)),...
            max(abs(r.margin)),max(abs(w-recovered),[],'all'),r.error]);
        counts(j)=counts(j)+size(r.rates,2);
        mins(j)=min(mins(j),min(r.rates,[],'all'));
        sums(j)=sums(j)+sum(r.rates,'all');
    end
end
assert(all(counts==1000) && all(mins>=floor-1e-8) && max(errors)<1e-7)
report=struct('draws',sum(counts),'streams',6*sum(counts),'minima',mins,...
    'averages',sums./counts,'worst',errors);
end
