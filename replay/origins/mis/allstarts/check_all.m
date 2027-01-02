function result=check_all(files)
% Verify every stationary check, legal position and maximin value from
% the MAT exchanges produced by refine_all.py. With no argument verify
% the public winner examples and all the reported stopping flags.
base=fileparts(mfilename('fullpath'));
names={'law','trial','before','after','early_winner','bfgs_steps',...
       'bfgs_calls','changes','bfgs_pass','second_steps','second_calls',...
       'gradient','slack','passed'};
[az,pol]=ndgrid([0 45 90],[30 50 70]);
[r,c]=ndgrid(0:19,0:19);
A=exp((2i*pi/3)*(sind(pol(:)).*cosd(az(:))*c(:)' + sind(pol(:)).*sind(az(:))*r(:)'));
first=reshape(1:400,20,20).';
slots=zeros(256,25);
for j=1:25
    x=floor((j-1)/5); y=mod(j-1,5);
    part=first(x+(1:16),y+(1:16));
    slots(:,j)=reshape(part.',[],1);
end
ref=[10^(-73.88/10) (.04*.0016)^2/.001];
labels={'single','archive'};
peak=zeros(1,4);count=0;rows=0;
seen=false(6000,2);assessed=seen;done=seen;rate=zeros(6000,2);
passed=zeros(1,2);
samples=~nargin;
extended=zeros(1,2);repairs=zeros(1,2);
if samples
    data=dir(fullfile(base,'results','block-*.json'));
    assert(numel(data)==188)
    files=cell(1,numel(data));
elseif ~iscell(files)
    files=cellstr(files);
end
for h=1:numel(files)
    if samples
        rec=jsondecode(fileread(fullfile(data(h).folder,data(h).name)));
        mat=[];
        for l=1:2
            item=rec(l);n=item.stop-item.first;
            assert(strcmp(item.law,labels{l}));
            seg=[(l-1)*ones(n,1),item.rows,item.slots,item.weights,nan(n,656)];
            assert(isequal(seg(:,2),(item.first:item.stop-1)'));
            [~,loc]=max(seg(:,4));
            assert(item.winner==loc-1+item.first)
            for v=1:numel(item.example)
                idx=item.example(v).trial-item.first+1;
                seg(idx,end-655:end)=item.example(v).x(:)';
            end
            assert(isfinite(seg(loc,end)))
            mat=[mat;seg]; %#ok<AGROW>
        end
    else
        item=load(files{h},'steps','keys');
        assert(isequal(item.keys(:),names(:)));
        mat=item.steps;
        assert(all(isfinite(mat(:))))
    end
    assert(size(mat,2)==688);
    for i=1:size(mat,1)
        a=mat(i,:); law=a(1)+1;trial=a(2)+1;
        assert(~seen(trial,law)&&a(4)>=a(3)-1e-9);
        seen(trial,law)=true;
        rows=rows+1;
        ok=(a(12)<=1e-5 && a(13)<=1e-6);
        assert(a(14)==ok);
        done(trial,law)=ok;rate(trial,law)=a(4);
        passed(law)=passed(law)+ok;
        assert(all(ismember(a(15:23),0:24))&&min(a(24:32))>=-1e-11&&abs(sum(a(24:32))-1)<1e-9)
        if isnan(a(end)),assert(samples&&ok);continue;end
        error=rebuild(a,A,slots,ref,law);
        peak=max(peak,error);
        count=count+1;assessed(trial,law)=true;
    end
end
assert(count>0&&isequal(seen(:,1),seen(:,2)));
if samples
    assert(rows==12000&&count>=376);
    extra=jsondecode(fileread(fullfile(base,'extra.json')));
    added=false(6000,2);
    for i=1:numel(extra)
        if iscell(extra),v=extra{i};else,v=extra(i);end
        law=find(strcmp(labels,v.law));
        at=v.trial+1;
        assert(isscalar(law)&&at>=1&&at<=6000&&~added(at,law))
        assert(assessed(at,law)&&~done(at,law)&&abs(rate(at,law)-v.initial)<1e-9)
        row=zeros(1,688);
        row([4 12 13])=[v.score v.gradient v.slack];
        assert(v.score>=v.initial-1e-9 && v.passed==(v.gradient<=1e-5 && v.slack<=1e-6))
        row(15:end)=[v.slots(:)' v.weights(:)' v.x(:)'];
        peak=max(peak,rebuild(row,A,slots,ref,law));
        added(at,law)=true;
        repairs(law)=repairs(law)+v.passed;
    end
    assert(isequal(added,~done))
    extended=sum(added,1);
else
    assert(isequal(seen,assessed));
end
result=struct('trials',rows,'designs',count,'max_errors',peak,'passed',passed,...
    'first',find(seen(:,1),1)-1,'stop',find(seen(:,1),1,'last'),...
    'extra',extended,'repairs',repairs);
end

function error=rebuild(a,A,slots,ref,law)
selected=a(15:23)'+1;
w=a(24:32)';
assert(min(w)>=-1e-11 && abs(sum(w)-1)<1e-9 && all(ismember(selected,1:25)));
x=a(33:end)';
phi=exp(1i*x(1:400));theta=exp(1i*x(401:656));
V=repmat(phi,1,25);
for j=1:25
    ids=slots(:,j);
    V(ids,j)=phi(ids).*theta;
end
F=A*V;
power=ref(law)*abs(F).^4;
den=1+(1-eye(9))*power;
f=log(power./den);
chosen=f(sub2ind([9 25],(1:9)',selected));
grad=zeros(1,656);
for k=1:9
    j=selected(k);g=F(:,j);
    J=-4*ref(law)*abs(g).^2.*imag((A.*V(:,j).').*conj(g));
    dp=J(k,:)/power(k,j)-sum(J([1:k-1,k+1:9],:),1)/den(k,j);
    grad=grad+w(k)*[dp dp(slots(:,j))];
end
error=abs([min(chosen)-a(4),norm(grad)-a(12),...
           w'*(chosen-min(chosen))-a(13),max(abs(max(f,[],2)-chosen))]);
assert(all(isfinite(error))&&max(error)<1e-7);
end
