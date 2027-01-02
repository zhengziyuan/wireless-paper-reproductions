function out=check_null_thresholds(input)
%CHECK_NULL_THRESHOLDS Locate changes across the absolute angular threshold.
% Run python -B angle_inputs.py fields.mat and supply that local file.
% Compare the same terminal angles on exported and newly reconstructed waves.
if nargin<1,input='fields.mat';end
bank=load(input,'H','G','R','users');
assert(isequal(size(bank.H),[16,16,70]) && isequal(size(bank.G),[25,16,70]))
assert(isequal(size(bank.R),[6,25,70]) && numel(bank.users)==70)
folder=fileparts(mfilename('fullpath'));
previous=path;
cleanup=onCleanup(@() path(previous)); %#ok<NASGU>
addpath(fileparts(folder));
labels={'Trust','Normalized'};
names={'Original','Null','Trace'};
maximum=zeros(1,3); diffs=zeros(1,2); scaled=0;
shifts=struct('case_id',{},'sample',{},'method',{},'saved',{},'same_fields',{},...
              'reconstructed',{},'replace_direct',{},'replace_feed',{},'replace_ground',{});
count=zeros(2,2); total=0; ids=[0 17]; tol=1e-6;
for ix=0:34
    q=jsondecode(fileread(fullfile(folder,'records',sprintf('grid-%02d.json',ix))));
    assert(q.index==ix)
    [H,G,R,~,cfg]=channel_bank(['physical-' q.panel],q.argument,ids);
    for j=1:2
        n=2*ix+j;
        assert(bank.users(n)==cfg.U)
        h=H(:,:,j);g=G(:,:,j);r=R(:,:,j);
        h0=bank.H(:,:,n);g0=bank.G(:,:,n);r0=bank.R(1:cfg.U,:,n);
        maximum=max(maximum,[relative(h,h0),relative(g,g0),relative(r,r0)]);
        for scale=1:2
            for m=1:3
                label=[labels{scale} '_' names{m}];
                a=q.results.(label).witnesses(j);
                if iscell(a),a=a{1};end
                assert(ids(j)==a.index)
                t=a.theta(:);
                [ref,energy]=angle_norm(h0,g0,r0,t,scale,m);
                live=angle_norm(h,g,r,t,scale,m);
                d=abs([ref live]-a.norm);
                scaled=max(scaled,d(1)/max(1,energy));
                diffs=max(diffs,d);
                pass=[ref;live]<=tol;
                count(:,1)=count(:,1)+((a.norm<=tol) & ~pass);
                count(:,2)=count(:,2)+((a.norm>tol) & pass);
                if any(pass~=(a.norm<=tol))
                    % Each intervention changes exactly one of the three fields.
                    shifts(end+1)=struct('case_id',ix,'sample',ids(j),'method',label,...
                       'saved',a.norm,'same_fields',ref,'reconstructed',live,...
                       'replace_direct',angle_norm(h,g0,r0,t,scale,m),...
                       'replace_feed',angle_norm(h0,g,r0,t,scale,m),...
                       'replace_ground',angle_norm(h0,g0,r,t,scale,m)); %#ok<AGROW>
                end
                total=total+1;
            end
        end
    end
end
assert(total==420 && max(maximum)<1e-6 && scaled<1e-6)
out=struct('states',total,'tol',tol,'channel_relative',maximum,...
           'peak_difference',diffs,'same_scaled',scaled,...
           'same_to_fail',count(1,1),'same_to_pass',count(1,2),...
           'rebuilt_to_fail',count(2,1),'rebuilt_to_pass',count(2,2),'crossings',{shifts});
end

function value=relative(x,y)
value=norm(x-y,'fro')/norm(y,'fro');
end

function [val,energy]=angle_norm(h,g,r,t,scale,method)
% Derive the angles directly from the complex channel gradient.
u=size(r,1); k=16-u;
D=h(1:k,:); D=D./vecnorm(D,2,2);
A=eye(16)-D'*D;
if method==1
    M=A*A;
else
    [U,~]=qr(D',0);
    M=eye(16)-U*U';
    if method==3,M=M*(real(trace(A*A))/u);end
end
B=r.*exp(1i*t.');
g=scale*g;
C=scale*h(k+1:end,:)+B*g;
Y=(C*C').*(1-eye(u));
V=C*M;
L=V-Y*C;
% The n-th derivative is 2 Re trace(L^H i B(:,n) g(n,:)).
val=norm(-2*imag(sum((g*L').*B.',2)));
energy=abs(real(C(:)'*V(:)))+norm(Y,'fro')^2/2;
end
