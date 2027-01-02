function out=review_joint()
% Recompute every target/draw comparison from digital signal powers.
% For seed 1 also reconstruct the channels, angular constraints, all scores
% and projected gradients before, after and after candidate selection.
home=fileparts(mfilename('fullpath'));
base=fullfile(fileparts(home),'isac');
addpath(base,'-begin');
info=jsondecode(fileread(fullfile(base,'run.json')));
c=info.settings(1:390,:);
assert(isequal(size(c),[390,9])&&all(c(:,9)==0));
pick=readmatrix(fullfile(home,'selection.csv'),'NumHeaderLines',1);
assert(isequal(size(pick),[390,101])&&isequal(pick(:,1),(0:389)'));
pick=pick(:,2:end)+1;
cfg=readtable(fullfile(home,'settings.csv'),'Delimiter',',');
assert(isequal(cfg.id,(0:389)'));
records=readmatrix(fullfile(home,'witnesses.csv'),'NumHeaderLines',1);
assert(isequal(size(records),[1170 15]));
pack.keys={'seed','rate','nmse','utility','inv','overlap','power_error',...
           'modulus','box','w_residual','phase_residual','rotation_residual'};
pack.jobs={};
examples=cell(390,1); P=cell(390,1);
R=zeros(390,100); E=R; A=R;
for i=1:390
    f=fullfile(home,'results',sprintf('run-%03d.json',i-1));
    q=jsondecode(fileread(f));
    assert(q.report.id==i-1 && q.example.id==i-1 && q.example.seed==1);
    examples{i}=q.example;
    lines=splitlines(string(q.csv));
    lines=lines(strlength(lines)>0);
    assert(numel(lines)==101);
    names=split(lines(1),',');
    values=str2double(split(lines(2:end),','));
    a=find(names=="seed");
    assert(isscalar(a)&&isequal(values(:,a),(1:100)'));
    for j=1:numel(pack.keys), assert(names(a+j-1)==string(pack.keys{j})); end
    y=values(:,a:end);
    assert(all(isfinite(y(:)))&&max(abs(y(:,4)-y(:,2)+c(i,6)*y(:,3)))<1e-8);
    R(i,:)=y(:,2)'; E(i,:)=y(:,3)'; A(i,:)=y(:,6)';
    assert(max(abs(y(1,:)-records(3*i-1,4:end))./max(1,abs(y(1,:))))<1e-7);
    if isequal(c(i,1:3),[2 2 2])
        p=q.powers;
        assert(isequal(size(p),[100 5])&&isequal(p(:,1),(1:100)')&&min(p(:))>=0);
        P{i}=p(:,2:5);
        assert(max(abs(throughput(P{i},1)-R(i,:)))<1e-8)
    else
        assert(isempty(q.powers))
    end
end
power=10.^((c(:,5)-30)/10);
choices=0; total=0; gap=0;
for i=1:390
    ok=all(c(:,[1:4,9])==c(i,[1:4,9]),2)&((c(:,8)<0)==(c(i,8)<0));
    ok=ok & all(c(:,7:8)<=c(i,7:8),2);
    r=R(i,:); e=E(i,:); u=r-c(i,6)*e;
    local=u;
    oracle=u;
    for j=find(ok)'
        scale=power(i)/power(j);
        if c(j,5)~=c(i,5)
            x=throughput(P{j},scale);
        else
            x=R(j,:);
        end
        valid=scale*A(j,:)>1e-14;
        value=x-c(i,6)*E(j,:);
        oracle(valid)=max(oracle(valid),value(valid));
        use=pick(i,:)==j;
        assert(all(valid(use)));
        u(use)=value(use);e(use)=E(j,use);r(use)=x(use);
        choices=choices+nnz(use);
        total=total+100;
    end
    gap=max([gap,abs(oracle-u)]);
    assert(gap<1e-8&&all(u>=local-1e-8));
    assert(nnz(pick(i,:)~=i)==cfg.other(i));
    assert(abs(mean(u)-cfg.utility(i))<1e-8&&abs(mean(r)-cfg.rate(i))<1e-8);
    assert(abs(mean(e)-cfg.nmse(i))<1e-8&&abs(std(u)/10-cfg.utility_se(i))<1e-8);
    assert(max(abs(records(3*i,5:7)-[r(1) e(1) u(1)]))<1e-7);
    for k=1:3
        h=(i-1)*3+k;
        src=i;
        if k==3,src=pick(i,1);end
        assert(isequal(records(h,1:3),[i-1 k-1 src-1]));
        if k==1,z=examples{src}.previous;else,z=examples{src}.solution;end
        m=prod(c(i,1:2)); users=c(i,3);
        w=reshape(z.w(1,:)+1i*z.w(2,:),m+users,m).';
        s.w=reshape(w*sqrt(power(i)/power(src)),1,m,m+users);
        s.phase=z.phase(1,:)+1i*z.phase(2,:);
        s.angle=z.angles(:)';
        s.config=c(i,:);s.records=records(h,4:end);s.id=h;
        pack.jobs{end+1}=s; %#ok<AGROW>
    end
end
assert(choices==39000);
report=verify_states({pack});
assert(report.count==1170);
out=struct('witnesses',report.count,'choices',choices,'comparisons',total,...
           'maximum_choice_gap',gap,'maximum_errors',report.peak);
end

function x=throughput(p,s)
x=sum(log2(1+s*p(:,1:2)./(.001+s*p(:,3:4))),2)';
end
