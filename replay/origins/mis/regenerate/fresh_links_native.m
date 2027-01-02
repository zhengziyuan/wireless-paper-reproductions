function stats=fresh_links_native(directory,first,stop)
%FRESH_LINKS_NATIVE Use the geometry list. Do not read Python phase states.
% FIRST and STOP optionally bound the global six-layout batches. FIRST is
% zero based. STOP is exclusive. Previously generated fixed controls are
% required when the selected window contains movable layouts.
src=fileparts(fileparts(mfilename('fullpath')));
oldpath=path;
cleanup=onCleanup(@() path(oldpath));
addpath(fullfile(src,'independent'),'-begin')
in=jsondecode(fileread(fullfile(directory,'plan.json')));
assert(strcmp(in.study,'links') && in.starts==6000)
fields=fieldnames(in.keys);
blocks=0;
for i=1:numel(fields)
    blocks=blocks+ceil(numel(in.keys.(fields{i}))/6);
end
if nargin<2,first=0;end
if nargin<3,stop=blocks;end
assert(isscalar(first) && isscalar(stop) && first==fix(first) && stop==fix(stop))
assert(0<=first && first<stop && stop<=blocks)
index=-1;
out=fullfile(directory,'exchange');
if ~isfolder(out),mkdir(out);end
fixed=containers.Map('KeyType','char','ValueType','any');
checked=0;
total=0;
opt=mis_options();
for group={'fixed','users','splits','map'}
    name=group{1};
    if ~isfield(in.keys,name)
        assert(in.patterns_only && any(strcmp(name,{'splits','map'})))
        continue
    end
    codes=in.keys.(name);
    for a=1:6:numel(codes)
        index=index+1;
        chosen=first<=index && index<stop;
        if index>=stop || (~chosen && ~strcmp(name,'fixed')),continue,end
        file=fullfile(out,sprintf('%s-%03d.json',name,a-1));
        if ~chosen,assert(isfile(file)),end
        q={};
        updated={};
        if isfile(file)
            part=jsondecode(fileread(file));
            assert(part.first==a-1 && strcmp(part.group,name))
            stored=part.rows;
            assert(numel(stored)==min(6,numel(codes)-a+1))
        else
            stored=[];
        end
        for i=a:min(a+5,numel(codes))
            k=codes{i};
            base=[];
            if ~strcmp(name,'fixed')
                g=mis_layout(k);
                base=fixed(sprintf('%dx%d-0x0-%d',g.first(1),g.first(2),g.K));
            end
            if isempty(stored)
                z=mis_case(k,base,opt);
            elseif iscell(stored)
                z=stored{i-a+1};
            else
                z=stored(i-a+1);
            end
            assert(strcmp(z.code,k) && z.screening.count==opt.starts)
            if strcmp(name,'fixed'),fixed(k)=z;end
            q{end+1}=z; %#ok<AGROW>
            if ~z.certificate.passed
                checked=checked+chosen;
                if isempty(stored)
                    x=mis_metric(z);
                    assert(x.certificate.passed && x.score>=z.score-1.e-8)
                    updated{end+1}=x; %#ok<AGROW>
                end
            end
            total=total+chosen;
        end
        if isempty(stored)
            block=struct('group',name,'first',a-1,'rows',{q},'updated',{updated});
            assert(~isfile(file))
            fid=fopen(file,'w','n','UTF-8');
            assert(fid>=0)
            closeFile=onCleanup(@() fclose(fid));
            fprintf(fid,'%s\n',jsonencode(block));
            clear closeFile
        end
        fprintf('%s %d / %d\n',name,min(a+5,numel(codes)),numel(codes))
    end
end
assert(index+1==blocks && total>0)
if first==0 && stop==blocks
    assert((in.patterns_only && total==6)||(~in.patterns_only && total==859))
end
stats=struct('solved',total,'follow_up',checked);
end
