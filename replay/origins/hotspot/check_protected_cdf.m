function result=check_protected_cdf(folder)
%CHECK_PROTECTED_CDF Independent count-mixture CDF for every protected link.
% No continuous Fourier inversion, numerical integration or Monte Carlo.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
files=dir(fullfile(folder,'outage','*.json'));
names={'0db','4a','4b'};
worst=zeros(1,5);total=0;keys=strings(1350,1);ord=0;
for f=1:numel(files)
    src=fileread(fullfile(folder,'outage',files(f).name));
    records=jsondecode(strrep(src,'"case"','"scenario"'));
    last='';
    for i=1:numel(records)
        row=records(i);
        pool='common-fields';
        if strcmp(row.group,'slot'),pool='frames';else,assert(strcmp(row.group,'field')),end
        id=sprintf('%s-%02d',row.group,row.scenario);
        if ~strcmp(id,last)
            q=jsondecode(fileread(fullfile(folder,pool,[id '.json'])));
            [~,~,~,~,~,L]=channel_bank(['physical-' names{1+q.db/10}],q.U,0);
            last=id;
        end
        n=row.user+1;
        assert(n<=16-q.U && row.U==q.U && row.db==q.db && abs(q.target-row.target)<1e-12)
        if isfield(q,'active'),assert(ismember(n-1,q.active)),end
        z=q.designs.(row.method);
        W=complex(z.W.real,z.W.imag);
        other=W(:,[1:n-1 n+1:end]);
        mu=L.mean(n,:);var=L.variance(n,:);
        desired=abs(mu*W(:,n))^2+var*abs(W(:,n)).^2;
        interference=sum(abs(mu*other).^2+var*abs(other).^2);
        moment=desired/(1+interference);
        assert(row.ten_percent>0 && row.ten_percent<row.target)
        [p,bt,o]=count_cdf(W(:,n),other,mu,var,row.target);
        [p10,b10,o10]=count_cdf(W(:,n),other,mu,var,row.ten_percent);
        ord=max([ord,o,o10]);
        worst=max(worst,[abs(moment-row.moment),abs(p-row.outage),abs(p10-.1),max(bt,b10),...
            abs(10*log10(q.target/row.ten_percent)-row.shortfall_dB)]);
        total=total+1;
        keys(total)=sprintf('%s-%s-%d',id,row.method,n);
    end
end
assert(total==1350 && numel(unique(keys))==total && max(worst)<2e-8 && worst(4)<1e-14)
result=struct('links',total,'evaluations',2*total,'errors',worst,'max_order',ord);
end


