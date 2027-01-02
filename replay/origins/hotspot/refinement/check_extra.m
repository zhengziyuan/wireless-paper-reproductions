function out=check_extra()
% Validate additional local steps without replacing the original comparison.
d=fileparts(mfilename('fullpath'));
top=fileparts(d);
old=path;reset=onCleanup(@()path(old));
addpath(top,fullfile(top,'apertures'),'-begin')
labels={'minimum','apertures','continuation'};
levels=[.25 .5 1 1.5];
counts=zeros(1,3);passes=counts;
peak=zeros(1,6);
for code=0:2
    files=dir(fullfile(d,[labels{code+1} '-*.csv']));
    for m=1:numel(files)
        q=readmatrix(fullfile(d,files(m).name),'NumHeaderLines',1);
        assert(size(q,2)==63 && all(isfinite(q),'all') && all(q(:,1)==code))
        assert(all((q(:,13)>0)==(max(q(:,10:11),[],2)<=1.e-5)) && all(q(:,12)<=40))
        assert(all(q(:,7)>=q(:,6)-1.1e-8))
        passes(code+1)=passes(code+1)+sum(q(:,13));
        key=unique(q(:,2:3),'rows');
        for j=1:size(key,1)
            i=key(j,1);k=key(j,2);
            z=q(q(:,2)==i & q(:,3)==k,:);
            ids=z(:,4).';
            assert(numel(unique(ids))==numel(ids))
            target=0;
            if code==0
                panel='4b';index=6;
                target=levels(i+1);
            elseif code==1
                panel='9';index=i;
            else
                f=jsondecode(fileread(fullfile(top,'transferred',sprintf('case-%02d.json',i))));
                panel=f.panel;index=f.index;
            end
            [H,G,B,~,cfg,law]=channel_bank(['physical-' panel],index,ids);
            assert(cfg.watts==100 && abs(cfg.threshold-10^.3)<1e-12)
            if code==1
                [flat,focus]=cell_response(i);
                if mod(k,2)==1,T=focus;else,T=flat;end
                weight=1;
                if k>1,weight=1/sqrt(4000*i);end
                B=law.ground.*T+(B-law.ground).*weight;
            end
            assert(all(cfg.U==z(:,5)))
            p=z(:,48:63).';
            s=z(:,17:16+cfg.U).';
            r=backmap(H,G,B,z(:,23:47).',p,true,[cfg.watts cfg.threshold]);
            values=sum(r.rates,1).';
            low=min(r.rates,[],1).';
            assert(min(low)>target-1e-8)
            slack=p(17-cfg.U:end,:);
            if target>0
                slack=slack.*(1-(2^target-1)./(2.^r.rates-1));
            end
            assert(min(sum(slack))>0 && min(s,[],'all')>=0)
            peak=max(peak,[max(abs(values-z(:,7))),max(abs(low-z(:,16))),...
                max(abs(r.power-z(:,14).')),max(abs(r.margin-z(:,15).')),...
                max(abs(slack./sum(slack,1)-s),[],'all'),r.error]);
            counts(code+1)=counts(code+1)+numel(ids);
        end
    end
end
assert(max(peak)<1e-7 && counts(1)>0)
out=struct('counts',counts,'passed',passes,'errors',peak);
end
