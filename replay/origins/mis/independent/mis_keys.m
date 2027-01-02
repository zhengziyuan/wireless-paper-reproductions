function out=mis_keys(file)
%MIS_KEYS Distinct physical geometries for the communication panels.
if nargin<1
    root=fileparts(mfilename('fullpath'));
    file=fullfile(root,'..','..','..','strict','validation',...
        'mis-communications-20261229','configurations.json');
end
t=jsondecode(fileread(file));
out=struct('fixed',{{}},'users',{{}},'splits',{{}},'map',{{}});
for figure=[7 8 11 10 9]
    if figure==9
        label='map';
    elseif figure==10
        label='splits';
    else
        label='users';
    end
    ids=find([t.figure]==figure);
    for i=ids(:)'
        for axis=1:2
            m=t(i).first(:)';
            n=t(i).second(:)';
            k=t(i).K;
            if axis==2
                m=fliplr(m);
                n=fliplr(n);
            end
            reference=m;
            if figure==10
                side=round(sqrt(t(i).SMS_elements));
                assert(side^2==prod(m)+prod(n))
                reference=[side side];
            end
            a=code(m,n,k);
            f=code(m,[0 0],k);
            b=code(reference,[0 0],k);
            out.fixed(end+(1:2))={f b};
            if ~strcmp(f,a) && (strcmp(label,'users') || ~ismember(a,out.users))
                out.(label){end+1}=a;
            end
        end
    end
end
labels=fieldnames(out);
keys={};
for i=1:numel(labels)
    label=labels{i};
    out.(label)=unique(out.(label),'stable');
    keys=[keys,out.(label)]; %#ok<AGROW>
end
assert(isequal([numel(out.fixed),numel(out.users),numel(out.splits),numel(out.map)],[127 75 72 585]))
assert(numel(unique(keys))==859)
end

function s=code(m,n,k)
if ~prod(n) || isequal(n,m)
    n=[0 0];
end
s=sprintf('%dx%d-%dx%d-%d',m(1),m(2),n(1),n(2),k);
end
