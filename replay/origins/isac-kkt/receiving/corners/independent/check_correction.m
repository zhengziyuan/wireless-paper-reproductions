function report=check_correction(input,folder)
%CHECK_CORRECTION Seven angle probes, initial corrections and two new shifts.
% Use an existing raw angles.mat input and a fresh temporary output folder.
% None of these 16 controls is substituted into the original 209 records.
root=fileparts(mfilename('fullpath'));
assert(~isfolder(folder) && ~isfile(folder))
s=load(input,'data');
T=readtable(fullfile(root,'directions.csv'),'TextType','string');
C=readtable(fullfile(root,'correction.csv'),'TextType','string');
D=readtable(fullfile(root,'bounded.csv'),'TextType','string');
X=jsondecode(fileread(fullfile(root,'corrected.json')));
Y=jsondecode(fileread(fullfile(root,'bounded.json')));
assert(numel(s.data)==209 && height(T)==7 && numel(X)==7 && numel(Y)==2)
ref=[C(C.stage=="probe",:);C(C.stage=="corrected",:);D];
assert(height(ref)==16)
steps=zeros(16,1);
data=cell(16,1);
for k=1:16
    n=ref.number(k);
    old=s.data{n};
    j=find(T.number==n);
    assert(isscalar(j) && old.part==1 && old.cfg(4)==0 && isempty(old.near))
    assert(old.setting==ref.id(k) && old.seed==ref.seed(k))
    z=old;
    z.number=k;
    if k<=7
        z.part=7;
        z.angles=T{j,{'x_bs','y_bs','z_bs','x_ris','y_ris','z_ris'}}';
    else
        if k<=14
            z.part=8;
            witness=X(k-7);
        else
            z.part=9;
            witness=Y(k-14);
        end
        assert(witness.number==n)
        z.angles=witness.angles(:);
        A=witness.w;
        assert(isequal(size(A),[2,size(old.w)]))
        z.w=reshape(A(1,:,:)+1i*A(2,:,:),size(old.w));
        b=witness.phase;
        z.phase=reshape(b(1,:)+1i*b(2,:),size(old.phase));
        assert(isequal(z.angles([1 2 4 5]),data{j}.angles([1 2 4 5])))
    end
    watts=10^((old.cfg(5)-30)/10);
    steps(k)=sqrt(norm(z.angles-old.angles)^2 + norm(z.w-old.w,'fro')^2/watts +...
                  36*norm(angle(z.phase.*conj(old.phase)))^2);
    data{k}=z;
end
assert(max(steps)<=1e-4 && max(abs(steps-ref.step))<1e-13)
mkdir(folder)
extra=fullfile(folder,'additional.mat');
save(extra,'data','-v7')
source=fullfile(folder,'additional-fields.mat');
report=audit_controls(extra,source,true);
e=load(source,'audit');
fields={'utility','rate','nmse','ordinary','w_residual','phase_residual','branch',...
        'slack','side','micro','tick','power_error','modulus'};
checked=zeros(16,numel(fields));
for k=1:16
    q=e.audit{k};
    assert(q.id==ref.id(k) && q.seed==ref.seed(k))
    assert(q.clear==ref.clear(k) && (q.side<=1e-5)==(ref.side(k)<=1e-5))
    assert((q.ordinary<=1e-5)==(ref.ordinary(k)<=1e-5))
    assert(abs(q.cosine-ref.min_cos(k))<4e-15 && q.cosine>1e-9)
    assert(sum(q.probes(:,7))==ref.eligible_probes(k))
    for j=1:numel(fields)
        f=fields{j};
        checked(k,j)=abs(q.(f)-ref.(f)(k));
    end
end
assert(max(checked,[],'all')<1e-7)
report.max_field_delta=cell2struct(num2cell(max(checked,[],1)),fields,2);
report.max_step=max(steps);
report.by_stage=[sum(ref.clear(1:7)),sum(ref.clear(8:14)),sum(ref.clear(15:16))];
end
