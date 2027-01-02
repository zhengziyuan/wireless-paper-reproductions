function report=check_hotspot_null(folder)
%CHECK_HOTSPOT_NULL Re-evaluate two physical channels per configuration.
% Project with reduced QR. Differentiate each real angle explicitly.
% The fixed-angle beam search is checked through the independent MATLAB
% Newton prices and downlink reconstruction in the parent directory.
if nargin<1,folder=fileparts(mfilename('fullpath'));end
original=path;
reset=onCleanup(@() path(original)); %#ok<NASGU>
addpath(fileparts(folder));
files=dir(fullfile(folder,'records','grid-*.json'));
assert(~isempty(files))
names={'Trust','Normalized'};
methods={'Original','Null','Trace'};
samples=[0,17]; total=0; over=0;
errors=zeros(1,12); derivative=zeros(1,2);
above=0;single_count=0;triangle=0;shortfall=0;
for j=1:numel(files)
    q=jsondecode(fileread(fullfile(files(j).folder,files(j).name)));
    assert(q.n==1000 && q.digits==8 && strcmp(files(j).name,sprintf('grid-%02d.json',q.index)))
    [H,G,B,t,cfg]=channel_bank(['physical-' q.panel],q.argument,samples);
    u=cfg.U;k=16-u;budget=[cfg.watts cfg.threshold];
    assert(cfg.watts==100 && abs(cfg.threshold-10^.3)<1e-12)
    [p,valid]=admit_channels(H,u,budget);
    assert(all(valid))
    for trial=1:2
        h=H(:,:,trial);g=G(:,:,trial);r=B(:,:,trial);
        D=h(1:k,:);D=D./vecnorm(D,2,2);
        [U,~]=qr(D',0);
        A=eye(16)-D'*D;
        Q=eye(16)-U*U';
        projected=real(trace(A*A))/u;
        weights={A*A,Q,projected*Q};
        above=above+(max(eig(D'*D))>2);
        errors(1)=max(errors(1),max([norm(D*Q,'fro'),norm(Q*Q-Q,'fro'),abs(trace(Q)-u)]));
        for factor=1:2
            for m=1:3
                key=[names{factor} '_' methods{m}];
                rec=q.results.(key);
                saved=rec.witnesses(trial);
                if iscell(saved),saved=saved{1};end
                assert(saved.index==samples(trial))
                angles=saved.theta(:);
                shares=saved.share(:);
                s=price_channels(h,g,r,angles,shares,p(:,trial),[],true,false,budget);
                z=backmap(h,g,r,angles,s.power,true,budget);
                C=h(k+1:end,:)+(r.*exp(1i*angles.'))*g;
                overlap=norm(C*U,'fro')^2/norm(C,'fro')^2;
                if u==1 && m>1
                    % A one-column null space gives an independent closed solution.
                    v=null(D);
                    assert(size(v,2)==1)
                    d=h(16,:)*v;
                    b=r(:).*(g*v);
                    peak=(abs(d)+sum(abs(b)))^2;
                    exact=abs(d+sum(b.*exp(1i*(angle(d)-angle(b)))))^2;
                    triangle=max(triangle,abs(peak-exact)/max(1,peak));
                    gap0=(peak-abs(C*v)^2)/max(1,peak);
                    assert(gap0>-1e-9)
                    shortfall=max(shortfall,gap0);
                    single_count=single_count+1;
                end
                leak=norm(h(1:k,:)*z.W(:,k+1:end),'fro')^2/k;
                rate=sum(z.rates(:));
                gap=max(s.gs)-shares.'*s.gs;
                [grad,hess,scale]=phase_test(h(k+1:end,:)*factor,g*factor,r,angles,weights{m});
                ev=max(eig((hess+hess')/2));
                raw=abs(norm(grad)-saved.norm);
                de=abs(ev-saved.curvature);
                dim=max([1,scale,norm(hess,'fro')]);
                assert(max(abs([saved.rate saved.overlap saved.spill]-...
                    [rec.raw.rate(saved.index+1) rec.raw.overlap(saved.index+1) rec.raw.spill(saved.index+1)]*1e-8))<5.1e-9)
                errors(2:end)=max(errors(2:end),[abs(rate-saved.rate) abs(overlap-saved.overlap) ...
                    abs(leak-saved.spill) abs(z.power-100) abs(z.margin) abs(gap-saved.active_gap) ...
                    raw de raw/dim de/dim norm(hess-hess','fro')/dim]);
                over=over+(saved.norm<=1e-6 && norm(grad)>1e-6);
                if trial==1
                    diff=probe(h(k+1:end,:)*factor,g*factor,r,t(:,trial),weights{m});
                    derivative=max(derivative,diff);
                end
                total=total+1;
            end
        end
    end
end
assert(total==12*numel(files) && max(errors(1:7)) < 1e-5)
assert(max(errors(10:12))<2e-6 && max(derivative)<2e-6)
report=struct('cases',numel(files),'states',total,'probes',total/2,'lambda_above_two',above,...
    'projection',errors(1),'rate',errors(2),'overlap',errors(3),'spill',errors(4),...
    'watts',errors(5),'protection',errors(6),'share_gap',errors(7),...
    'angle_norm',errors(8),'curvature',errors(9),'scaled_angle',errors(10),...
    'scaled_curvature',errors(11),'symmetry',errors(12),'angle_crossings',over,...
    'directional',derivative(1),'second',derivative(2),'single_count',single_count,...
    'triangle',triangle,'iterative_shortfall',shortfall);
assert(triangle<1e-10)
if numel(files)==35,assert(single_count==80),end
end

function [grad,hess,energy,value]=phase_test(d,g,r,t,Q)
% Differentiate by displacing one complex column contribution at a time.
R=r.*exp(1i*t.');
C=d+R*g;
mask=1-eye(size(C,1));
Y=C*C'.*mask;
V=C*Q;
L=V-Y*C;
reward=real(C(:)'*V(:));cost=norm(Y,'fro')^2/2;
value=reward-cost;
energy=abs(reward)+cost;
n=numel(t);
X=zeros(numel(C),n);T=X;
for a=1:n
    D=1i*R(:,a)*g(a,:);
    dY=(D*C'+C*D').*mask;
    dL=D*Q-dY*C-Y*D;
    X(:,a)=D(:);T(:,a)=dL(:);
end
grad=2*real(X'*L(:));
hess=2*real(X'*T + diag(1i*(L(:)'*X)));
end

function dy=probe(d,g,r,t,Q)
v=cos((1:numel(t))');v=v/norm(v);
e=2e-5;
[a,L]=phase_test(d,g,r,t,Q);
[left,~,~,f0]=phase_test(d,g,r,t-e*v,Q);
[right,~,~,f1]=phase_test(d,g,r,t+e*v,Q);
dy=[abs((f1-f0)/(2*e)-a'*v)/max(1,norm(a)),...
    norm((right-left)/(2*e)-L*v)/max(1,norm(L*v))];
end
