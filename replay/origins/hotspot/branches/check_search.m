function out=check_search(root)
%CHECK_SEARCH Resolve prices independently for both programs and all probes.
here=fileparts(mfilename('fullpath'));
if nargin<1,root=fileparts(here);end
a=jsondecode(fileread(fullfile(here,'python.json')));
b=jsondecode(fileread(fullfile(here,'matlab.json')));
g=jsondecode(fileread(fullfile(root,'transfer-admission.json')));
out=struct('pairs',0,'states',0,'rate_error',0,'shortfall',0,'power_error',0,'residual_error',0);
assert(numel(a.samples)==16 && numel(b.samples)==16)
for i=1:numel(a.samples)
    x=a.samples(i); y=b.samples(i);
    if iscell(g.grid),p=g.grid{1+x.setting};else,p=g.grid(1+x.setting);end
    assert(x.setting==y.setting && x.draw==y.draw && strcmp(x.key,y.key))
    [H,G,B,~,data]=channel_bank(['physical-' p.panel],p.index,x.draw);
    budget=[data.watts data.threshold];
    assert(budget(1)==100 && abs(budget(2)-10^.3)<1e-12)
    [base,ok]=admit_channels(H,data.U,budget);
    assert(ok)
    w=[x.shares(:),y.shares(:)];
    t=[x.angles(:),y.angles(:)];
    values=[x.history(end),y.history(end)];
    for j=1:12
        z=x.trials(j);
        w(:,2+j)=z.shares(:); %#ok<AGROW>
        t(:,2+j)=z.angles(:); %#ok<AGROW>
        values(2+j)=z.rate; %#ok<AGROW>
    end
    ids=ones(1,14);
    H=H(:,:,ids);G=G(:,:,ids);B=B(:,:,ids);
    q=price_channels(H,G,B,t,w,base(:,ids),[],true,false,budget);
    r=backmap(H,G,B,t,q.power,true,budget);
    d=max(abs(values-sum(r.rates,1)));
    e=max(abs(r.power-budget(1)));
    gap=max(q.gs,[],1)-sum(q.gs.*w,1);
    ang=sqrt(sum(q.gp.^2,1));
    dg=max(abs([x.share_gap,y.share_gap,x.angle_norm,y.angle_norm]-[gap(1:2),ang(1:2)]));
    assert(d<1e-7 && e<1e-7 && min(r.margin)>-1e-8 && dg<1e-7)
    out.rate_error=max(out.rate_error,d);
    out.shortfall=max(out.shortfall,-min(r.margin));
    out.power_error=max(out.power_error,e);
    out.residual_error=max(out.residual_error,dg);
    out.pairs=out.pairs+1;
    out.states=out.states+numel(values);
end
end
