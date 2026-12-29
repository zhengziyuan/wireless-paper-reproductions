function [V,details,y]=chapter_sdp(c,B,phi)
% Maximize a log sum on the complex correlation cone. Rank is adaptive.
n=numel(phi)+1;X=[conj(phi(:));1];iterations=0;
for k=1:n
    for step=0:120
        [V,cost,gap,D,S,y,e,negative,terms]=proof(c,B,X);
        if gap<=1e-7
            lo=min(eig((V+V')/2));diagerr=max(abs(diag(V)-1));
            margin=min(eig(diag(y)-D));
            assert(gap>=0 && diagerr<1e-11 && lo>=-1e-11 && margin>=-1e-12);
            details=[gap diagerr lo margin cost k iterations];
            return
        end
        if step==120,break;end
        [g,H,Q]=curvature(B,X,S,terms);
        scale=norm(g);
        if scale<=1e-12,break;end
        [U,E]=eig(H,'vector');
        shift=max(0,-min(E))+max(1e-14*max(1,max(E)),min(1e-3,.01*scale));
        v=U*((U'*g)./max(E+shift,1e-16));
        slope=real(g'*v);
        assert(isfinite(slope) && slope>0);
        dir=reshape(Q*v,n,2*k);
        delta=dir(:,1:k)+1i*dir(:,k+1:end);
        X=search(c,B,X,cost,delta,slope);
        iterations=iterations+1;
    end
    assert(e<0 && k<n,'Correlation SDP did not certify a solution');
    X(:,k+1)=0;
    delta=zeros(size(X));delta(:,end)=.3*negative;
    X=search(c,B,X,cost,delta,0);
end
error('No full-cone certificate');
end

function t=logargs(c,B,V)
n=size(V,1);
t=c+real(reshape(B,n*n,[])'*V(:));
end

function [V,v,delta,D,S,y,low,negative,t]=proof(c,B,X)
n=size(X,1);
V=X*X';t=logargs(c,B,V);assert(all(isfinite(t) & t>0));
v=sum(log2(t));D=reshape(reshape(B,n*n,[])*(1./(log(2)*t)),n,n);D=(D+D')/2;
y=real(diag(D*V));S=diag(y)-D;
[Q,E]=eig(S,'vector');
[low,k]=min(E);negative=Q(:,k);
L=Q.*sqrt(max(E.',0));
shift=norm(S-L*L','fro')+1e-11*(1+norm(S,'fro'));
y=y+shift;
delta=sum(y)-real(trace(D*V));
end

function [g,H,Q]=curvature(B,X,S,t)
% Unit row spheres. Construct a block Householder tangent basis
% with columns grouped by real and imaginary components.
[n,r]=size(X);h=2*n*r;
U=[real(X),imag(X)];
U(:,1)=U(:,1)+1-2*(U(:,1)<0);
U=U./sqrt(sum(U.^2,2));
V=repmat(eye(n),2*r,1).*U(:);
Q=[zeros(n,h-n);eye(h-n)]-2*V*V(n+1:end,:)';
T=kron(eye(r),S);
Sreal=[real(T),-imag(T);imag(T),real(T)];
dots=reshape(pagemtimes(B,X),n*r,[]);
J=(2./t).*[real(dots);imag(dots)]'*Q;
H=2*Q'*Sreal*Q+(J'*J)/log(2);
H=(H+H')/2;g=sum(J,1)'/log(2);
end

function Z=search(c,B,X,old,dir,slope)
alpha=min(1,.35/max(1e-15,max(sqrt(sum(abs(dir).^2,2)))));
for k=1:60
    Z=X+alpha*dir;Z=Z./sqrt(sum(abs(Z).^2,2));
    t=logargs(c,B,Z*Z');
    if min(t)>0 && sum(log2(t))>=old+1e-4*alpha*slope-2e-14*(1+abs(old)),return;end
    alpha=.5*alpha;
end
error('No feasible factor step');
end
