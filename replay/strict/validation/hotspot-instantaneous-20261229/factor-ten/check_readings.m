function out=check_readings()
% Independent interval intersections and clustered tail arithmetic.
local=fileparts(mfilename('fullpath'));
m=jsondecode(fileread(fullfile(local,'..','reference.json')));m=m.readings;
u=jsondecode(fileread(fullfile(local,'..','user-readings.json')));
r=jsondecode(fileread(fullfile(local,'labels.json')));
s=jsondecode(fileread(fullfile(local,'summary.json')));
method={'NoRIS','RandRIS','AO20','TwoStage','AO100'};
link=[1 2 3 4 3];
candidates={'file','caption'};
valid=zeros(1,2);missed=0;maxerr=0;
allTests=0;
for g={'7a','7b'}
    k=matlab.lang.makeValidName(g{1});t=u.(k);
    for j=1:2
        type=candidates{j};db=t.([type '_db']);
        switch db
            case 10
                raw=m.x4a;
            case 20
                raw=m.x4b;
            otherwise
                error('factor');
        end
        z=r.per_user.(k).(type);
        assert(z.db==db && isequal(size(raw.values),[5 6]));
        for h=1:5
            a=t.means(link(h));b=raw.values(h,6)/6;
            e=raw.four_pixel_increment/6;
            diff=6*max((a-.005)-(b+e),(b-e)-(a+.005));
            test=z.tests.(method{h});
            assert((diff>0)==test.disjoint);
            maxerr=max(maxerr,abs(diff-test.separation));
            if ismember(h,[1 2 4]) && diff<=0,valid(j)=valid(j)+1;end
            allTests=allTests+1;
        end
    end
end
assert(isequal(valid,[6 0]));
for h=1:5
    w=m.x6.values(h,:);
    low=sum(w-4*5.5/463);high=sum(w+4*5.5/463);
    avg=m.x6.legend(h);
    lim=6*[avg-.005,avg+.005];
    total=m.x4b.values(h,6)+[-1,1]*m.x4b.four_pixel_increment;
    obs=[max(low-lim(2),lim(1)-high),max(low-total(2),total(1)-high),...
        max(lim(1)-total(2),total(1)-lim(2))];
    z=r.bars.(method{h});
    assert(isequal(obs>0,[false h==4 h==4]));
    maxerr=max(maxerr,max(abs(obs-[z.to_legend.separation,z.to_total.separation,z.legend_to_total.separation])));
    missed=missed+(obs(2)>0);
    allTests=allTests+3;
end
assert(maxerr<1e-12 && allTests==35);
% In pooled user counts the cluster tail allowance is six times the
% equivalent 1000-channel deviation in counts.
perBank=sqrt(-500*log(.05/192));
assert(abs(s.confidence.radius*1000-perBank)<1e-10);
labels={'NoRIS','RandRIS','AO','TwoStage'};lanes={'py','mt'};
ex=zeros(2,2);ex2=ex;seen=0;
for l=1:2
    w=s.(lanes{l}).figure7;
    for panel={'x7a','x7b'}
        item=w.(panel{1});
        for db={'x10','x20'}
            a=item.(db{1});
            j=find(strcmp(a.assignment,candidates));
            found=0;robust=0;matches=0;
            for h=1:4
                p=a.cdf.(labels{h});
                for k=1:3
                    v=p(k);t=v.p*6000;
                    assert(v.n==6000 && v.missing==0 && abs(round(t)-t)<1e-9);
                    b=v.known_below_interval;c=v.known_through_interval;
                    matches=matches+(b<t && t<=c);
                    excess=max(b-t,t-c);
                    found=found+(excess>6*perBank);
                    robust=robust+(excess>6*(perBank+a.capped_channels));
                    seen=seen+1;
                end
            end
            assert(found==a.excluded.population && robust==a.excluded.allow_all_caps && matches==a.overlap);
            ex(l,j)=ex(l,j)+found;ex2(l,j)=ex2(l,j)+robust;
        end
    end
end
assert(seen==96);
out=struct('intersections',valid,'bar_sum_misses',missed,'source_tests',allTests,'error',maxerr,...
           'quantiles',seen,'excluded',ex,'allow_capped',ex2);
end
