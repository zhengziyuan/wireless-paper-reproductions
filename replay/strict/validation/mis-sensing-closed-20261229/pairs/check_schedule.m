function result=check_schedule(groups,jobs)
% Prove upper levels in the finite pair relaxation by ruling out every
% strictly better common assignment. All offsets in this exchange are one-based.
result=zeros(numel(jobs),4);
for j=1:numel(jobs)
    v=jobs{j}; tab=groups{v.layout};
    m=tab.layout(1);
    U=tab.shifts; k=size(tab.directions,1);
    power=10^((double(v.power)-30)/10)*10^(-73.88/10);
    total=power*(m*m)^4;
    prior=total/(1+(ceil(double(v.targets)/U)-1)*total);
    if k==1
        level=total; tests=0;
    else
        cost=cell(k,k); level=Inf;
        for h=1:size(tab.pairs,1)
            % The row-wise upper triangle is the column-wise lower triangle.
            amp=zeros(U);amp(tril(true(U)))=tab.amplitude(h,:);
            amp=amp+tril(amp,-1)';
            p=power*min(amp+1.e-8,m*m).^4;
            d=1:U+1:U^2;
            p(d)=p(d)./(1+p(d));
            a=tab.pairs(h,1)+1;b=tab.pairs(h,2)+1;
            cost{a,b}=p;
            level=min(level,p(v.offsets(a),v.offsets(b)));
        end
        assert(numel(v.offsets)==k)
        [better,tests]=extend(cost,level,U,[]);
        assert(~better,'An improved assignment exists')
    end
    top=10*log10(min(level,prior));
    assert(abs(top-v.bound)<1.e-8)
    result(j,:)=[j,top,abs(top-v.bound),tests];
end
end

function [ok,tests]=extend(cost,value,U,assignment)
a=numel(assignment)+1;
ok=false;tests=1;
possible=true(1,U);
for u=1:a-1
    possible=possible & (cost{u,a}(assignment(u),:)>value);
end
if a==size(cost,1)
    ok=any(possible);
    return
end
for offset=find(possible)
    [ok,n]=extend(cost,value,U,[assignment offset]);
    tests=tests+n;
    if ok,return,end
end
end
