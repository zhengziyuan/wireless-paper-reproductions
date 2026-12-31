function rows=check_direct(src)
% Independent bisection for the single-served-terminal control.
% No reference rates or Python beam coefficients enter the calculation.
if nargin==0,src=fullfile(fileparts(mfilename('fullpath')),'scenes.json');end
scenes=jsondecode(fileread(src));
rows=cell(18,1);n=0;
for db=[0 10 20]
    for u=1:6
        n=n+1;x=scenes(u);
        assert(x.U==u)
        H=zeros(16);
        for i=1:16
            for j=1:16
                H(i,j)=exp(2i*pi*norm(x.pos_array(i,:)-x.pos_user(j,:))/x.lambda_c);
            end
        end
        k=16-u;beta=10^(db/10);m=x.mu_S_u(:);
        V=zeros(u,6);
        for j=1:u
            R=m(k+j)/(1+beta)*(eye(16)+beta*H(:,k+j)*H(:,k+j)');
            V(j,:)=solve(R,H,beta,m,k);
        end
        rows{n}=struct('U',u,'db',db,'table',V);
    end
end
end

function score=solve(R,H,beta,m,k)
P=25;t=0.5;
alpha=1+beta/t;delta=1+1/t;
Z=2*beta*P+(1+beta)./m(1:k);
L=max(real(eig((R+R')/2)));
lo=0;hi=P*L;
W=complex(zeros(16,k));
for it=1:56
    ratio=(lo+hi)/2;
    C=L*eye(16)+ratio*R;
    gain=P*L-ratio;
    for i=1:k
        Q=alpha*(H(:,i)*H(:,i)')-delta*eye(16);
        [v,d]=eig((Q+Q')/2,(C+C')/2,'chol','vector');
        [e,a]=max(real(d));
        assert(e>0)
        unit=v(:,a);
        W(:,i)=unit*sqrt(Z(i)/real(unit'*Q*unit));
        gain=gain-real(W(:,i)'*C*W(:,i));
    end
    if gain>=0,lo=ratio;else,hi=ratio;end
end
s=L*(P-norm(W,'fro')^2);
v=real(trace(W'*R*W));
margin=alpha*abs(diag(H(:,1:k)'*W)).^2-delta*sum(abs(W).^2,1).'-Z;
assert(max(abs(margin))<1e-8 && hi-lo<1e-9 && abs(s/(v+1)-ratio)<1e-8)
score=[log2(1+s/v) log2(1+s/(1+v)) s v max(abs(margin)) hi-lo];
end
