function out=check_geometry(folder,root)
%CHECK_GEOMETRY Direction, power and dual checks on all eight case-13 controls.
if nargin<1 || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2,root=fullfile(fileparts(fileparts(folder)),'strict','validation');end
s=jsondecode(fileread(fullfile(folder,'case13-geometry.json')));
x=jsondecode(fileread(fullfile(root,'hotspot-fig10-case13-20261229','python','inputs.json')));
assert(isequal([x.U x.K x.N x.J x.M x.satellite_db x.ground_db x.nhu_db x.total_power_w],[1 15 16 16 25 20 0 3 100]))
[~,~,~,~,P,L]=channel_bank('physical-4b',1,0);
assert(P.U==1 && P.ratio==100 && P.watts==100)
A=x.mean_inputs.nhu_mean;
H=cat(3,complex(A.real,A.imag),L.mean(1:15,:));
D=cat(3,x.mean_inputs.nhu_variance,L.variance(1:15,:));
assert(min(D(:))>0 && max(abs(abs(H(:)).^2./D(:)-100))<1e-8)
level=vecnorm(H,2,2);
pattern=abs(H)./level;
phase=H./abs(H);
names=sort(fieldnames(s));assert(numel(names)==8)
g=zeros(8,1);d=g;err=g;target=10^.3;
for j=1:8
    f=names{j};b=s.(f);ix=double(f)-double('A')+1;
    assert(all(ix==1 | ix==2) && numel(ix)==3 && b.watts==100)
    h=level(:,:,ix(1)).*pattern(:,:,ix(2)).*phase(:,:,ix(3));
    diffuse=abs(h).^2/100;
    v=complex(b.V.real,b.V.imag);
    p=b.prices(:);q=b.shares(:);
    assert(max(abs(vecnorm(v)-1))<1e-12 && all([p;q]>0) && abs(sum(p)-1)+abs(sum(q)-1)<2e-12)
    W=v.*sqrt(q.'*100);
    F=abs(h*W).^2+diffuse*abs(W).^2;
    a=diag(F);F(1:16:end)=0;
    r=a./(1+sum(F,2));
    % A generalized Rayleigh quotient bounds the desired share for any beam.
    B=h'*(p.*h)+diag(p.'*diffuse)+eye(16)/100;
    fractions=zeros(15,1);
    for i=1:15
        C=p(i)*(h(i,:)'*h(i,:)+diag(diffuse(i,:)));
        fractions(i)=max(real(eig((C+C')/2,(B+B')/2,'chol')));
    end
    cap=max(fractions)/(1-max(fractions));
    g(j)=min(r)-b.lower;
    d(j)=b.upper-cap;
    err(j)=max(abs([r-b.lower;cap-b.lower]));
    assert(g(j)>0 && d(j)>0 && cap>=min(r)-1e-9 && b.upper-b.lower<1e-7)
    assert((min(r)>target && b.lower>target) || (cap<target && b.upper<target))
end
assert(s.AAA.lower>target && s.BBB.upper<target && max(err)<1e-7)
out=struct('controls',numel(names),'minimum_primal_margin',min(g),...
    'minimum_dual_margin',min(d),'largest_difference',max(err));
end
