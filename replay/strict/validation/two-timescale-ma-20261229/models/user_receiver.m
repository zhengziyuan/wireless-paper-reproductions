function [r,power,leak]=user_receiver(job,pos,mode)
% Compute beams and signals on the true instantaneous channel.
N=job.N;M=job.M;
assert(ismember(N,[4 6]) && M==N-1 && job.power==1 && job.kappa==100);
assert(isequal(size(pos),[N 2]));
z=permute(complex(job.nlos_re,job.nlos_im),[2 3 1]);
assert(isequal(size(z),[N M 1000]));
t=job.geometry.elevation(:);p=job.geometry.azimuth(:);
D=[cos(t).*sin(p),sin(t)];
scale=sqrt(1e-4*job.geometry.distances_m(:)'.^(-2.8)/101);
H=(10*exp(2i*pi*pos*D')+z).*scale;
if strcmp(mode,'MRT')
    W=H./sqrt(sum(abs(H).^2,[1 2]));
else
    assert(strcmp(mode,'ZF'));
    G=pagemtimes(H,'ctranspose',H,'none');
    W=pagemtimes(H,hermitian_inverse(G));
    W=W./sqrt(M*sum(abs(W).^2,1));
end
Y=pagemtimes(H,'ctranspose',W,'none');
flat=reshape(Y,M^2,[]);
signal=abs(flat(1:M+1:end,:)).^2;
flat(1:M+1:end,:)=0;
leak=max(abs(flat(:)));
cross=reshape(sum(abs(reshape(flat,M,M,[])).^2,2),M,[]);
r=sum(log2(1+signal./(1e-11+cross)),1)';
power=max(abs(sum(abs(W).^2,[1 2])-1),[],'all');
assert(isreal(r) && numel(r)==1000 && all(isfinite(r)) && all(r>0));
assert(power<1e-8 && (strcmp(mode,'MRT') || leak<1e-9));
end

function V=hermitian_inverse(G)
% All intermediate principal minors of the covariance are positive.
[M,~,B]=size(G);
V=complex(zeros(M,M,B));V(1,1,:)=1./real(G(1,1,:));
for j=2:M
    r=1:j-1;u=G(r,j,:);
    v=pagemtimes(V(r,r,:),u);
    h=real(G(j,j,:)-pagemtimes(u,'ctranspose',v,'none'));
    assert(all(h(:)>0));
    V(r,r,:)=V(r,r,:)+pagemtimes(v,'none',v,'ctranspose')./h;
    V(r,j,:)=-v./h;V(j,r,:)=permute(conj(V(r,j,:)),[2 1 3]);
    V(j,j,:)=1./h;
end
end
