function result=no_reflector(sample,rho)
if nargin<2,rho=10;end
assert(isscalar(rho) && rho>0 && rho<=1000)
% Fixed BS and no reflected path. No phase block or free rotation remains.
% The design carries all K data and M sensing columns at every step.
M=prod(sample.shape); K=size(sample.H,2);
P=sample.power; R=sample.shape(1); C=sample.shape(2);
assert(K>=2 && K<=6 && M>=4 && M<=8 && numel(sample.target)==66)
assert(ismember(sample.b,[0 2]) && isscalar(P) && P>0)
[x,y]=ndgrid((0:R-1)-(R-1)/2,(0:C-1)-(C-1)/2);
xy=[x(:),y(:)];
H=zeros(M,K);
for k=1:K
    for h=1:2
        d=reshape(sample.directions(k,h,:),3,1);
        if d(3)>0
            H(:,k)=H(:,k)+sample.gains(k,h)*sqrt(2*(sample.b+1))*d(3)^(sample.b/2)*exp(1i*pi*xy*d(1:2));
        end
    end
end
[E,A]=ndgrid(-45:18:45,-180:36:180);
assert(numel(A)==66)
e=E(:);a=A(:);
S=exp(1i*pi*xy*[cosd(e).*cosd(a),cosd(e).*sind(a)]').*...
    (sqrt(2*(sample.b+1))*max(0,sind(e)).^(sample.b/2).*(e>0))';
t=double((a>=18 & a<=36 & e>=18 & e<=36)|(a>=126 & a<=144 & e>=0 & e<=18));
err=max([max(abs(H-sample.H),[],'all'),max(abs(S-sample.S),[],'all'),max(abs(t-sample.target(:)))]);
assert(err<1e-11 && sum(t)==2)
[u,L,v]=svd(H'*H);sg=diag(L);
inverse=zeros(K,1);mask=sg>1e-12*max(sg);inverse(mask)=1./sg(mask);
W=[H*v*diag(inverse)*u',.1*eye(M)];
W=W*sqrt(P)/norm(W,'fro');
init=max(abs(W-sample.w),[],'all');
W0=W;
% Each row in the history describes a complete W block.
history=zeros(500,17);
[~,~,~,~,~,~,~,a0,value]=metrics(W,H,S,t,[],rho);
obj=zeros(501,1);obj(1)=value;
outer=false;
norms=sum(abs(S).^2,1)';
for step=1:500
    amp=a0;
    D=2*amp^2;
    Lsum=sum(12*P*norms.^2+4*amp*t.*norms);
    y0=value;
    [Y,tot,sig,Z,p]=metrics(W,H,S,t,amp,rho);
    peak=zeros(1,5);mininc=Inf;nBis=0;why=0;
    for j=1:10000
        mu=sig./(tot-sig);eta=diag(Y(:,1:K))./tot;
        Q=(H.*((1+mu).*abs(eta).^2)')*H'/log(2);
        B=zeros(size(W));
        B(:,1:K)=H.*transpose((1+mu).*eta)/log(2);
        g=4*S*((p-amp*t).*Z);
        Q=Q+rho*Lsum/(2*D)*eye(M);
        B=B+rho/(2*D)*(Lsum*W-g);
        [U,L]=eig((Q+Q')/2);d=real(diag(L));
        assert(min(d)>0)
        proj=U'*B;
        power=sum(abs(proj).^2,2);
        dual=0.;
        if sum(power./d.^2)>P
            lo=0.;hi=1.;
            while sum(power./(d+hi).^2)>P
                hi=2*hi;
            end
            while hi-lo>1e-12*max(1,hi)
                mid=(hi+lo)/2;
                if sum(power./(d+mid).^2)>P, lo=mid; else, hi=mid; end
                nBis=nBis+1;
            end
            dual=hi;
        end
        V=U*(proj./(d+dual));
        residual=norm((Q+dual*eye(M))*V-B,'fro');
        pwr=sum(abs(V(:)).^2);
        peak=max(peak,[pwr,residual,dual*abs(pwr-P),residual/max(norm(B,'fro'),1),dual]);
        [Y,tot,sig,Z,p,~,~,~,curr]=metrics(V,H,S,t,amp,rho);
        assert(isfinite(curr) && curr>=value-1e-7 && pwr<=P+1e-7)
        mininc=min(mininc,curr-value);
        rel=(curr-value)/max(abs(value),realmin);
        relstep=norm(V-W,'fro')/max(norm(W,'fro'),realmin);
        W=V;value=curr;
        if rel<1e-6,why=1;break;end
        if relstep<1e-6,why=2;break;end
    end
    [~,~,~,~,~,rate,nmse,a0,after,sinr]=metrics(W,H,S,t,[],rho);
    assert(after>=y0-1e-7 && all(isfinite(peak)))
    obj(step+1)=after;
    history(step,:)=[amp,y0,value,j,why,rel,relstep,nBis,mininc,peak,after,rate,nmse];
    value=after;
    if (after-y0)/max(abs(y0),realmin)<1e-5
        outer=true;break
    end
end
result=struct('index',sample.index,'field_error',err,'init_error',init,'initial_re',real(W0),'initial_im',imag(W0),...
    'w_re',real(W),'w_im',imag(W),'objective',obj(1:step+1),'iterations',step,'ao_stop',outer,...
    'full',outer && all(history(1:step,5)>0),'rate',rate,'nmse',nmse,'iota',a0,'sinr',sinr,...
    'history',history(1:step,:));
end

function [Y,tot,sig,Z,p,rate,nmse,amp,value,sinr]=metrics(W,H,S,t,amp,rho)
K=size(H,2);Y=H'*W;tot=sum(abs(Y).^2,2)+.001;
sig=abs(diag(Y(:,1:K))).^2;
Z=S'*W;p=sum(abs(Z).^2,2);
if nargout>5
    rate=sum(log2(tot./(tot-sig)));
    if isempty(amp)
        overlap=t'*p;
        assert(overlap>1e-14)
        amp=(p'*p)/overlap;
    end
    nmse=sum((p-amp*t).^2)/(2*amp^2);
    value=rate-rho*nmse;
    sinr=sig./(tot-sig);
end
end
