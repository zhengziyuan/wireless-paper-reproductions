function out=review_rescan(after,folder)
% Rebuild all secondary transfers from local refined beam matrices.
% AFTER is a list of after-only exchange files. FOLDER contains the score
% and witness tables from the same run of run_refinement.py study.
home=fileparts(mfilename('fullpath'));
base=fullfile(fileparts(home),'isac');
addpath(base,'-begin');
if nargin<2, folder=home; end
if ischar(after)||isstring(after), after=cellstr(after); end
meta=jsondecode(fileread(fullfile(base,'run.json')));
cfg=meta.settings;
keys={'seed','rate','nmse','utility','inv','overlap','power_error',...
      'modulus','box','w_residual','phase_residual','rotation_residual'};
bank=cell(390,1);
index=zeros(390,100);
for f=1:numel(after)
    entries=load(after{f},'jobs','keys');
    assert(isequal(entries.keys(:),keys(:)));
    for j=1:numel(entries.jobs)
        z=entries.jobs{j};
        k=double(z.id)-2999;
        assert(k>0&&k<=390&&isempty(bank{k}));
        assert(isequal(double(z.config(:)'),cfg(k,:)));
        ids=z.records(:,1);
        assert(numel(ids)==numel(unique(ids))&&all(ids>=1&ids<=100));
        index(k,ids)=1:numel(ids);
        bank{k}=z;
    end
end
source=readmatrix(fullfile(folder,'rescan-sources.csv'),'Delimiter',',','NumHeaderLines',1);
assert(isequal(size(source),[390 101])&&isequal(source(:,1),(0:389)'));
copy=source(:,2:end)-999;
mask=copy>0&copy~=(1:390)';
expected=jsondecode(fileread(fullfile(folder,'rescan.json')));
assert(nnz(mask)==expected.other_after);
used=false(size(mask));
pack.keys=keys;
pack.jobs={};
count=0;
listing=dir(fullfile(folder,'fields','states-*.csv'));
for f=1:numel(listing)
    file=fullfile(listing(f).folder,listing(f).name);
    fid=fopen(file,'r');
    names=strsplit(fgetl(fid),',');
    fclose(fid);
    assert(isequal(names,[{'id','source'},keys]));
    data=readmatrix(file,'Delimiter',',','NumHeaderLines',1);
    assert(all(isfinite(data(:))));
    for i=unique(data(:,1))'+1
        sub=data(data(:,1)==i-1,:);
        ids=sub(:,3);
        dest=cfg(i,:);
        assert(all(mask(i,ids))&&~any(used(i,:))&&isequal(find(mask(i,:)),ids'));
        assert(all(copy(i,ids)==sub(:,2)'+1));
        used(i,ids)=true;
        m=dest(1)*dest(2);
        u=dest(3);
        n=numel(ids);
        q.config=dest;
        q.id=3999+i;
        q.records=sub(:,3:end);
        q.w=complex(zeros(n,m,m+u));
        q.phase=complex(zeros(n,36));
        q.angle=zeros(n,6);
        for h=1:n
            k=sub(h,2)+1;
            s=cfg(k,:);
            assert(k~=i&&all(s([1:4,9])==dest([1:4,9]))&&...
                   (s(8)<0)==(dest(8)<0)&&all(s(7:8)<=dest(7:8)));
            idx=index(k,ids(h));
            assert(idx>0);
            q.w(h,:,:)=10^((dest(5)-s(5))/20).*bank{k}.w(idx,:,:);
            q.phase(h,:)=bank{k}.phase(idx,:);
            q.angle(h,:)=bank{k}.angle(idx,:);
            count=count+(dest(5)~=s(5));
        end
        pack.jobs{end+1}=q; %#ok<AGROW>
    end
end
assert(isequal(mask,used)&&count==expected.scaled_after);
out=verify_states({pack});
assert(out.count==nnz(mask)&&out.checked==nnz(any(mask,2)));
out.scaled=count;
fprintf('Newly transferred states %d, with power changes %d.\n',out.count,count);
end
