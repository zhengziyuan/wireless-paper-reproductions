function [rates,info]=displacement_samples(job,nominal,delta)
% Figure 18. Two same-draw designs, no clipping or redesign after displacement.
% nominal is 2 by N by 2. The first index chooses MRT or ZF.
% delta is 51 by N by 2. The results have dimensions 1000 by 2 by 51.
N=job.N; M=job.M;
assert(ismember(N,[4 6]) && M==N-1 && job.power==1 && job.kappa==100);
z=permute(complex(job.nlos_re,job.nlos_im),[2 3 1]);
assert(isequal(size(z),[N M 1000]));
t=job.geometry.elevation(:);p=job.geometry.azimuth(:);
D=[cos(t).*sin(p),sin(t)];
scale=sqrt((1e-4/1e-11)*job.geometry.distances_m(:)'.^(-2.8)/101);
assert(isequal(size(nominal),[2 N 2]) && isequal(size(delta),[51 N 2]));
rates=zeros(1000,2,51);
box=zeros(51,2);spacing=box;
for k=1:51
    shift=reshape(delta(k,:,:),N,2);
    assert(max(abs(shift(:)))<=(k-1)/1000+eps);
    for mode=1:2
        x=reshape(nominal(mode,:,:),N,2)+shift;
        s=hypot(x(:,1)-x(:,1)',x(:,2)-x(:,2)');
        s(1:N+1:end)=Inf;
        box(k,mode)=min([2 N/2]-abs(x),[],'all');
        spacing(k,mode)=min(s,[],'all')-.5;
        H=(10*exp(2i*pi*x*D')+z).*scale;
        G=pagemtimes(H,'ctranspose',H,'none');
        if mode==1
            flat=reshape(G,M*M,[]);
            main=real(flat(1:M+1:end,:));
            flat(1:M+1:end,:)=0;
            cross=reshape(sum(abs(reshape(flat,M,M,[])).^2,2),M,[]);
            snr=main.^2./(sum(main,1)+cross);
        else
            snr=1./(M*diagonal_of_inverse(G));
        end
        assert(all(isfinite(snr(:))) && min(snr(:))>0);
        rates(:,mode,k)=sum(log2(1+snr),1)';
    end
end
assert(all(box(1,:)>=-1e-6) && all(spacing(1,:)>=-1e-6));
info=struct('mean',reshape(mean(rates,1),2,51)','room',box,'spacing',spacing);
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
