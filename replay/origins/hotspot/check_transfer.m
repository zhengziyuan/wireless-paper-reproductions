function report=check_transfer(folder)
%CHECK_TRANSFER Recreate panel centres, check link budgets and selected beams.
% Run after unzipping all files in the hotspot directory.
root=fileparts(mfilename('fullpath'));
if nargin==0,folder=fullfile(root,'transferred');end
record=jsondecode(fileread(fullfile(root,'transfer-admission.json')));
assert(numel(record.grid)==48 && record.identity<1e-10)
maxima=zeros(1,10);
admitted=0;states=0;settings=0;
for j=1:numel(record.grid)
    r=get(record.grid,j);
    [H,G,B,t,par]=channel_bank(['physical-' r.panel],r.index,0:999);
    u=r.users;k=16-u;
    budget=[par.watts par.threshold];
    assert(abs(par.ratio-r.ratio)<1e-10 && abs(par.amplitude-r.amplitude)<1e-12)
    assert(par.layout==r.source_layout && par.U==r.users && par.M==25)
    assert(par.watts==r.watts && abs(par.threshold-r.threshold)<1e-14)
    assert(abs(par.watts*r.gain/r.bandwidth-0.05)<1e-13)
    [base,ok,x]=admit_channels(H,u,budget);
    assert(nnz(ok)==r.admitted && isequal(reshape(find(~ok)-1,[],1),reshape(r.excluded,[],1)))
    admitted=admitted+sum(ok);
    maxima(1)=max([maxima(1),abs(x.minimum-r.min_upper),abs(x.maximum-r.max_upper)]);
    name=fullfile(folder,sprintf('case-%02d.json',j-1));
    if ~isfile(name),continue,end
    q=jsondecode(fileread(name));
    assert(strcmp(q.panel,r.panel) && q.index==r.index)
    settings=settings+1;
    ids=find(ok);
    keys=fieldnames(q.methods);
    for m=1:numel(keys)
        label=keys{m}; use=~strcmp(label,'Direct');
        method=q.methods.(label);v=q.raw.(label);
        assert(numel(v)==r.admitted && abs(mean(v)-method.mean.mean)<1e-7)
        for s=1:numel(method.samples)
            a=get(method.samples,s);
            c=a.draw+1;assert(ok(c))
            W=a.beam.real+1i*a.beam.imag;
            angle=a.angles(:);
            C=H(:,:,c);
            if strcmp(label,'Random')
                maxima(2)=max(maxima(2),max(abs(angle-t(:,c))));
            end
            if use
                C(k+1:end,:)=C(k+1:end,:)+B(:,:,c)*diag(exp(1i*angle))*G(:,:,c);
            end
            M=abs(C*W).^2;
            sinr=diag(M)./(1+sum(M.*(1-eye(16)),2));
            scores=log2(1+sinr(k+1:end));
            maxima(3)=max(maxima(3),abs(norm(W,'fro')^2-r.watts));
            maxima(4)=max(maxima(4),max(abs(sinr(1:k)-r.threshold)));
            maxima(5)=max(maxima(5),max(abs(scores-a.rates(:))));
            maxima(6)=max(maxima(6),abs(sum(scores)-v(ids==c)));
            % Re-solve prices by Newton starting from the protected-only link.
            wt=a.weights(:);
            y=price_channels(H(:,:,c),G(:,:,c),B(:,:,c),angle,wt,base(:,c),[],use,false,budget);
            z=backmap(H(:,:,c),G(:,:,c),B(:,:,c),angle,y.power,use,budget);
            maxima(7)=max(maxima(7),max(abs(y.power-a.prices(:))));
            maxima(8)=max([maxima(8),abs(y.rate-sum(scores)),max(abs(z.rates(:)-scores))]);
            maxima(9)=max(maxima(9),abs(max(y.gs)-wt.'*y.gs-a.gap));
            if ismember(label,{'Joint','Alternating'})
                maxima(10)=max(maxima(10),abs(norm(y.gp)-a.angle));
            end
            states=states+1;
        end
    end
end
assert(max(maxima)<1e-5)
report=struct('profiles',numel(record.grid),'admitted',admitted,'settings',settings,...
    'states',states,'errors',maxima);
end

function y=get(z,i)
if iscell(z),y=z{i};else,y=z(i);end
end
