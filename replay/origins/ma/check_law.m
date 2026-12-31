function r = check_law(root, keys)
% Direct endpoint covariance replay and conditional-rate quadrature.
if nargin<1 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<2
    keys={'p-100-30','p-6-30','k-6-25','k-6-30','k-6-35',...
          's-8-5','s-8-10','s-8-15'};
end
geo=loadjson(root,'inputs','geometry');
a=loadjson(root,'inputs','fields-00');
d=loadjson(root,'inputs','fields-25');
waves=cat(1,complex(a.real,a.imag),complex(d.real,d.imag));
scores=0; checks=0; worst=zeros(1,5);
for j=1:numel(keys)
    key=keys{j};
    q=loadjson(root,'results',key);
    audit=loadjson(root,'conditional',key);
    cfg=q.setup;
    assert(strcmp(q.key,key) && strcmp(audit.key,key) && cfg.trace==600);
    N=cfg.n; M=cfg.m; K=cfg.kappa; p=cfg.power;
    for model={'iid','bessel','sinc'}
        name=model{1};
        for mode={'MRT','ZF'}
            method=mode{1};
            c=q.(method).trace;
            obs=zeros(50,10);
            for g=1:50
                t=reshape(c.terminal(g,:,:),[N,2]);
                u=reshape(geo.folded(g,1:M,:),[M,2]);
                b=geo.gain(g,1:M);
                mu=exp(2i*pi*t*u.').*sqrt(K*b/(1+K));
                delta=sqrt((t(:,1)-t(:,1).').^2+(t(:,2)-t(:,2).').^2);
                S=eye(N);
                if strcmp(name,'sinc')
                    arg=2*pi*delta;
                    S(arg>0)=sin(arg(arg>0))./arg(arg>0);
                elseif strcmp(name,'bessel')
                    S=besselj(0,2*pi*delta);
                end
                L=sqrtm(S);
                assert(norm(L*L-S,'fro')<1e-10 && min(eig(S))>0);
                for draw=1:10
                    H=mu+L*reshape(waves(g,draw,1:N,1:M),[N,M])/sqrt(K+1);
                    if strcmp(method,'MRT')
                        W=H*(sqrt(p)/norm(H,'fro'));
                        Y=abs(H'*W).^2;
                        gain=diag(Y);
                        Y(1:M+1:end)=0;
                        obs(g,draw)=sum(log2(1+gain./(1+sum(Y,2))));
                    else
                        invNorm=sum(abs(pinv(H)).^2,2);
                        obs(g,draw)=sum(log2(1+p/M./invNorm));
                        if g==1 && draw==1
                            % Discard the desired column. H_-1 fixes the nulling space.
                            Q=null(H(:,2:end)');
                            G=Q'*S*Q*(p/M)*b(1)/(1+K);
                            y=sqrt(p/M)*(Q'*mu(:,1));
                            [rates,reciprocal]=integrateLaw(G,y);
                            w=audit.ZF.(name).examples(1);
                            worst(2)=max(worst(2),abs(rates-w.rate));
                            worst(3)=max(worst(3),abs(reciprocal-w.inverse));
                            checks=checks+1;
                        end
                    end
                end
                scores=scores+10;
                if strcmp(method,'MRT')
                    A=zeros(N,N,M);
                    T=0;
                    for i=1:M
                        A(:,:,i)=mu(:,i)*mu(:,i)' + b(i)/(1+K)*S;
                        T=T+real(trace(A(:,:,i)));
                    end
                    total=0;
                    for i=1:M
                        own=A(:,:,i);
                        d4=real(trace(own))^2+real(trace(own*own))-norm(mu(:,i))^4;
                        other=sum(A,3)-own;
                        total=total+log2(1+d4/(T/p+real(trace(own*other))));
                    end
                    worst(1)=max(worst(1),abs(total-audit.MRT.(name).means(g)));
                end
            end
            if isfield(c.curves,name)
                record=c.curves.(name);
                worst(4)=max(worst(4),abs(mean(obs,'all')-record.mean(end)));
                worst(5)=max(worst(5),abs(mean(obs(:,end))-record.last(end)));
            end
        end
    end
end
assert(max(worst)<1e-7 && checks==numel(keys)*3 && scores==numel(keys)*3000);
r=struct('checks',checks,'scores',scores,'errors',worst);
end

function [rate,inv]=integrateLaw(G,y)
% Independent adaptive integration in the original projected coordinates.
% Use the determinant and a linear solve directly, without the eigendecomposition.
a=integral(@(t) arrayfun(@(s) moment(s,G,y,true),t),0,Inf,...
           'AbsTol',1e-10,'RelTol',1e-10);
b=integral(@(t) arrayfun(@(s) moment(s,G,y,false),t),0,Inf,...
           'AbsTol',1e-10,'RelTol',1e-10);
rate=a/log(2);
inv=b;
end

function f=moment(s,G,y,lograte)
B=eye(length(y))+s*G;
v=-s*real(y'*(B\y))-log(real(det(B)));
if lograte
    if s==0, f=real(trace(G))+norm(y)^2; else, f=-exp(-s)*expm1(v)/s; end
else
    f=exp(v);
end
end

function x=loadjson(root,folder,name)
x=jsondecode(fileread(fullfile(root,folder,[name '.json'])));
end
