function report = replay_beams(path)
% Recheck the ten retained designs independently in MATLAB (no optimizer).
if nargin < 1
    path = fullfile(fileparts(mfilename('fullpath')), 'selected.json');
end
q = jsondecode(fileread(path));
faces = fieldnames(q);
report = struct('states',0,'values',0,'items',struct());
for a=1:numel(faces)
    fig = q.(faces{a}); languages = fieldnames(fig);
    for b=1:numel(languages)
        cases = fig.(languages{b});
        for item={'MIS','SMS'}
            name = item{1}; s = cases.(name);
            key = sprintf('f%d_%s_%s',s.figure,languages{b},name);
            r = one_state(s);
            assert(abs(r.binary_min-s.saved_binary)<=5e-12);
            assert(abs(r.projected-s.saved_kkt)<=(1e-12+double(s.figure==11)*1e-8));
            report.items.(key)=r;
            report.states=report.states+1;
            report.values=report.values+numel(r.curves);
        end
    end
end
assert(report.states==10);
end

function r = one_state(s)
M = prod(s.ms1); N = prod(s.ms2); k = s.users;
r1 = s.ms1(1); c1 = s.ms1(2); r2 = s.ms2(1); c2 = s.ms2(2);
phi = complex(s.phi(:,1),s.phi(:,2)); theta = [];
if N > 0
    theta = complex(s.theta(:,1),s.theta(:,2));
end
assert(numel(phi)==M && numel(theta)==N && all(abs(abs([phi;theta])-1)<1e-11));
indices = zeros(1,0);
if N > 0
    indices = zeros((r1-r2+1)*(c1-c2+1),N); place = 0;
    for i=0:r1-r2
        for j=0:c1-c2
            place = place + 1;
            for el=0:N-1
                indices(place,el+1)=(i+floor(el/c2))*c1+j+mod(el,c2)+1;
            end
        end
    end
end
U = size(indices,1);
if s.figure==11 && N>0
    assert(U==29);
end
X=reshape(s.X,k,U);
assert(max(abs(sum(X,2)-1))<=1e-11 && min(X(:))>=-1e-12);
A=ones(M,U);
for u=1:U
    if N>0
        A(indices(u,:),u)=theta;
    end
end
az = [linspace(-60,60,k)';linspace(-90,90,361)'];
ij=0:M-1;
steer=exp(1i*pi*sind(45)*(cosd(az)*floor(ij/c1)+sind(az)*mod(ij,c1)));
q=steer*(A.*phi); gamma=.01*abs(q).^2;
r.curves = gamma(k+1:end,:); gamma=gamma(1:k,:);
[~,ix]=max(X,[],2);
r.binary_min=min(gamma(sub2ind([k U],(1:k)',ix)));
v=sum(X.*gamma,2);
r.relaxed_min=min(v);
p=exp((min(v)-v)/s.mu); p=p/sum(p);
gx=-p.*gamma;
gz=steer(1:k,:)'*(-.02*p.*X.*q(1:k,:));
gp=sum(gz.*conj(A),2);
gt=zeros(N,1);
for u=1:U
    if N>0
        loc=indices(u,:); gt=gt+conj(phi(loc)).*gz(loc,u);
    end
end
grad=[gp;gt];
phase=[phi;theta];
ph=norm(grad-real(grad.*conj(phase)).*phase);
res=zeros(size(X));
for i=1:k
    v=X(i,:)-gx(i,:);
    w=sort(v,'descend');
    shifts=(cumsum(w)-1)./(1:U);
    last=find(w>shifts,1,'last');
    res(i,:)=X(i,:)-max(v-shifts(last),0);
end
r.projected=hypot(ph,norm(res,'fro'));
r.printed=hypot(ph,norm(gx-mean(gx,2),'fro'));
r.printed_pass=r.printed<=1e-6;
r.projected_pass=r.projected<=1e-6;
r.zero_weights=sum(X(:)==0);
end
