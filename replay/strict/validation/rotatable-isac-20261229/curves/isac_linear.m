function out=isac_linear(file,summary)
% Check the linear objective, paired panel identities and all 37 weights.
if nargin==0
    here=fileparts(mfilename('fullpath'));
    file=fullfile(here,'readings.json');
    summary=fullfile(here,'relationships.json');
end
a=jsondecode(fileread(file));q=jsondecode(fileread(summary));
T=[2 4 6;3 5 7;8 9 10;11 12 13;14 15 16];
rows=0;fail=zeros(5,1);peak=0;
for j=1:5
    V=cell(1,3);
    for c=1:3
        p=a.figures.(sprintf('x%d',T(j,c)));
        y=struct2cell(p.series);
        assert(numel(y)==6);
        for k=1:6
            assert(isequal(y{k}.x(:),p.domain(:)));
            V{c}(:,k)=y{k}.y(:);
        end
    end
    D=V{1}(:)+10*V{3}(:)-V{2}(:);
    J=rows+(1:numel(D));rows=rows+numel(D);
    mask=abs(D)<=[q.objective(J).tolerance].';
    assert(all(mask==[q.objective(J).passes].'));
    fail(j)=nnz(~mask);
    peak=max(peak,max(abs(D-[q.objective(J).residual].')));
end
rho=[(1:9)/10,1:9,10:10:90,100:100:1000];
assert(isequal(rho,q.weights(:).'));
test=struct2cell(a.figures.x17.series);
bad=zeros(4,1);n=bad;dom=bad;
for i=1:4
    x=test{i}.x(:);y=test{i}.y(:);n(i)=numel(y);
    score=y-x*rho;
    gap=max(score,[],1)-score;
    margin=gap-2*2e-5*(10+.7*rho);
    bad(i)=nnz(all(margin>0,2));
    dom(i)=nnz(any((x+2*.7*2e-5<x.')&(y-2*10*2e-5>y.'),1));
end
assert(rows==186 && peak<1e-11 && isequal(fail,[0;0;0;0;16]));
assert(isequal(n,[18;22;29;37]) && isequal(bad,[10;13;19;21]) && all(dom==0));
out=struct('rows',rows,'peak',peak,'misses',fail,'counts',n,'unsupported',bad,'dominated',dom);
end
