function out=trace_search(root)
%TRACE_SEARCH Full-batch repeat, retaining the controls on separated draws.
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
reports={}; n=0; worst=0;
for j=0:47
    a=jsondecode(fileread(fullfile(root,'transferred',sprintf('case-%02d.json',j))));
    b=jsondecode(fileread(fullfile(root,'physical-native',sprintf('mt-%02d.json',j))));
    assert(isequal(b.admitted(:),(0:999)') && a.n==1000)
    for tag={'Joint','Alternating'}
        key=tag{1};
        x=a.raw.(key); y=b.(key).rates;
        threshold=1e-5;
        if strcmp(key,'Alternating'),threshold=.1;end
        watch=find(abs(x(:)-y(:))>threshold)-1;
        if isempty(watch),continue,end
        [q,d]=native_study(['physical-' a.panel],a.index,0:999,tag,false,watch);
        z=q.(key).rates;
        err=max(abs(z(:)-y(:)));
        worst=max(worst,err);
        for t=1:numel(watch)
            r=d.(key){t};
            assert(abs(r.history(end)-z(1+watch(t)))<1e-8)
            r.key=key;r.draw=watch(t);r.setting=j;
            reports{end+1}=r; %#ok<AGROW>
        end
        n=n+numel(y);
    end
end
out=struct('checked',n,'error',worst,'samples',{reports});
end
