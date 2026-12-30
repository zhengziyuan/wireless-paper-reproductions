function result=correlated_means(job,paths)
% Evaluate two scattering models on each branch's own sequence of positions.
% The preceding design has no covariance term. All 1,000 draws are used.
N=job.N;M=job.M;
assert(ismember(N,[6 8]) && M==5 && job.power==1 && job.correlated);
z=permute(complex(job.nlos_re,job.nlos_im),[2 3 1]);
assert(isequal(size(z),[N M 1000]));
theta=job.geometry.elevation(:); phi=job.geometry.azimuth(:);
D=[cos(theta).*sin(phi),sin(theta)];
gain=1e-4*job.geometry.distances_m(:).^(-2.8)/1e-11;
k=job.kappa;
stddev=sqrt(gain'/(1+k));
smallest=Inf; worst=0; 
for a=1:2
    if a==1
        X=paths.MRT;
    else
        X=paths.ZF;
    end
    count=size(X,1);
    assert(isequal(size(X),[count N 2]) && count>=2 && count<=10001);
    curve=zeros(count,2);
    if a==1, analytical=zeros(count,1); end
    for step=1:count
        t=reshape(X(step,:,:),N,2);
        phase=exp(2i*pi*(t*D'));
        R=besselj(0,2*pi*hypot(t(:,1)-t(:,1)',t(:,2)-t(:,2)'));
        [V,L]=eig((R+R')/2,'vector');assert(all(L>0));
        S=(V.*sqrt(L)')*V';
        worst=max(worst,norm(S*S-R,'fro')); smallest=min(smallest,min(L));
        if a==1
            q=real(diag(phase'*R*phase));
            second=trace(R*R);
            gram=abs(phase'*phase).^2;
            cross=(gain*gain').*(k^2*gram + k*(q+q') + second)/(1+k)^2;
            cross(1:M+1:end)=0;
            signal=gain.^2.*(N^2+(2*k*q+second)/(1+k)^2);
            analytical(step)=sum(log2(1+signal./(N*sum(gain)+sum(cross,2))));
        end
        for j=1:2
            if j==1, diffuse=z; else, diffuse=reshape(S*reshape(z,N,[]),N,M,[]); end
            H=(sqrt(k)*phase+diffuse).*stddev;
            G=pagemtimes(H,'ctranspose',H,'none');
            if a==1
                tr=reshape(G,M*M,[]);
                main=real(tr(1:M+1:end,:));
                tr(1:M+1:end,:)=0;
                interference=reshape(sum(abs(reshape(tr,M,M,[])).^2,2),M,[]);
                snr=main.^2./(sum(main,1)+interference);
            else
                snr=1./(M*diagonal_of_inverse(G));
            end
            assert(all(isfinite(snr(:))) && min(snr(:))>0);
            curve(step,j)=mean(sum(log2(1+snr),1));
        end
    end
    if a==1
        result.MRT_iid=curve(:,1);result.MRT_corr=curve(:,2);result.MRT_moments=analytical;
    else
        result.ZF_iid=curve(:,1);result.ZF_corr=curve(:,2);
    end
end
assert(worst<1e-11 && smallest>0);
result.root_error=worst;result.minimum_eigenvalue=smallest;
end

function y=diagonal_of_inverse(G)
% Schur complement recursion for positive definite channel Gram matrices.
% The u-th zero-forcing row has squared norm (G^{-1})_uu.
M=size(G,1);draws=size(G,3);
B=complex(zeros(M,M,draws));
B(1,1,:)=1./real(G(1,1,:));
for j=2:M
    rows=1:j-1;
    x=G(rows,j,:);
    v=pagemtimes(B(rows,rows,:),x);
    s=real(G(j,j,:)-pagemtimes(x,'ctranspose',v,'none'));
    assert(min(s(:))>0);
    B(rows,rows,:)=B(rows,rows,:)+pagemtimes(v,'none',v,'ctranspose')./s;
    B(rows,j,:)=-v./s;
    B(j,rows,:)=permute(conj(B(rows,j,:)),[2,1,3]);
    B(j,j,:)=1./s;
end
A=reshape(B,M^2,draws);y=real(A(1:M+1:end,:));
end
