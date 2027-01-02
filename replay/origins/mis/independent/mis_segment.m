function r=mis_segment(label,first,stop,folder,keys,seconds)
%MIS_SEGMENT Solve a range of zero-based keys. Stop is exclusive.
if nargin<4
    folder=fullfile(fileparts(mfilename('fullpath')),'states');
end
if nargin<5
    keys=mis_keys();
end
if nargin<6
    seconds=inf;
end
codes=keys.(label);
assert(first>=0 && first<stop && stop<=numel(codes))
opt=mis_options();
if ~strcmp(label,'fixed')
    directory=dir(fullfile(folder,'fixed-*.json'));
    bank=containers.Map('KeyType','char','ValueType','any');
    for i=1:numel(directory)
        path=fullfile(folder,directory(i).name);
        block=jsondecode(fileread(path));
        values=struct2cell(block);
        for j=1:numel(values)
            q=values{j};
            assert(~isKey(bank,q.code) && prod(q.second)==0)
            bank(q.code)=q;
        end
    end
    assert(bank.Count==numel(keys.fixed))
end
clock=tic;
rows=cell(1,stop-first);
t=zeros(1,stop-first);
taken=0;
for j=first+1:stop
    if toc(clock)>seconds,break,end
    key=codes{j};
    g=mis_layout(key);
    fixed=[];
    if g.N
        name=sprintf('%dx%d-0x0-%d',g.first(1),g.first(2),g.K);
        fixed=bank(name);
    end
    t0=tic;
    q=mis_case(key,fixed,opt);
    taken=taken+1;
    rows{taken}=q;
    t(taken)=toc(t0);
    if mod(taken,10)==0 || taken==1
        fprintf('%s %d %s %.8f %.2fs\n',label,j-1,key,q.score,toc(clock))
    end
end
assert(taken>0)
r=struct('label',label,'first',first,'stop',stop,'next',first+taken,...
    'rows',{rows(1:taken)},'seconds',t(1:taken),'options',opt,'elapsed',toc(clock));
end
