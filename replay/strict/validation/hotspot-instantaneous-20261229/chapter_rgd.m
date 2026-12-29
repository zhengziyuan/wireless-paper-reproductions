function [phi,seq,cuts,residual,peak]=chapter_rgd(f,cap,previous)
% Positive-gradient retraction with all fifty original Armijo candidates.
assert(ismember(cap,[5000 100000]) && f.noise==1);
R=f.cascade;D=f.direct;G=f.nhu;[u,m,n]=size(R);
A=eye(n);
for j=1:size(G,1)
    x=G(j,:)';
    A=A-(x*x')/real(x'*x);
end
K=reshape(permute(R,[1,3,2]),n*u,m);
phi=f.phi0(:);seq=zeros(cap+1,1);cuts=zeros(cap,1);peak=0;first=0;
if nargin==3
    assert(cap==100000 && numel(previous.trace)==5001 && previous.residual>1e-6);
    phi=previous.phi(:);
    seq(1:5001)=previous.trace;cuts(1:5000)=previous.halvings;first=5000;
end
for it=first:cap
    H=D+reshape(K*phi,u,n);
    gram=H*H';gram(1:u+1:end)=0;
    V=(H*A)*A'-gram*H;
    theta=2*real(1i*phi.*(V(:)'*K).');
    g=1i*phi.*theta;
    sq=real(g'*g);
    last=sqrt(sq)<=1e-6 || it==cap;
    value=exact(D,R,phi,A);
    if it>0,assert(value==seq(it+1));else,seq(1)=value;end
    if mod(it,250)==0 || last
        [ref,original]=strict_hotspot_core('criterion_gradient',D,R,G,phi);
        err=max(abs(g-original(:)));peak=max(peak,err);
        assert(ref==value && err<1.e-10 && abs(norm(phi)-sqrt(m))<1e-10);
        if last
            residual=norm(original);
            assert((residual<=1e-6)==(sqrt(sq)<=1e-6));
            break
        end
    end
    alpha=pow2(1/sqrt(sq),-(0:49));
    found=false;
    for j=[1 21]
        if j==1,h=20;else,h=50;end
        vals=alpha(j:h);
        Z=phi+g*vals; Z=Z./abs(Z);
        C=D+reshape(K*Z,u,n,[]);
        U=pagemtimes(C,A);
        E=reshape(sum(abs(U).^2,[1,2]),1,[]);
        M=pagemtimes(C,'none',C,'ctranspose');
        M=reshape(M,u*u,[]);
        M(1:u+1:end,:)=0;
        loss=.5*sum(abs(M).^2,1);
        mask=(E-loss-value)>=1e-4*sq*vals-1e-12*(1+E+loss+abs(value));
        assert(all(isfinite(E+loss)));
        for p=find(mask)
            v=exact(D,R,Z(:,p),A);
            if v-value>=1e-4*vals(p)*sq
                found=true;
                phi=Z(:,p);seq(it+2)=v;cuts(it+1)=j+p-2;
                break
            end
        end
        if found,break;end
    end
    assert(found,'Gradient step exhausted all 50 trials');
end
seq=seq(1:it+1);cuts=cuts(1:it);
assert(min(diff(seq))>=-1e-10 && peak<1e-10 && max(abs(abs(phi)-1))<1e-11);
end

function value=exact(D,R,phi,A)
[u,m,n]=size(R);H=D;
for k=1:u,H(k,:)=H(k,:)+phi.'*reshape(R(k,:,:),m,n);end
P=H*A;loss=0;
for k=1:u
    for l=1:k-1,loss=loss+abs(H(k,:)*H(l,:)')^2;end
end
value=sum(abs(P(:)).^2)-loss;
end
