function out=check_ceiling(file)
% Independent check using transmit-dimension Cholesky factors throughout.
t=load(file);
assert(isequal(size(t.d),[1000 6 16]) && isequal(size(t.g),[1000 10 16]));
assert(isequal(size(t.a),size(t.d)) && min(t.price,[],'all')>=0 && min(t.p,[],'all')>=0);
gamma=10^.3-1.e-5;
N=numel(t.sizes);U=zeros(1000,N);err=zeros(1,2);least=inf;
for i=1:1000
    G=squeeze(t.g(i,:,:));v=t.price(i,:);
    M=eye(16)+G'*diag(v)*G;
    M=(M+M')/2;
    for k=1:10
        A=M-(1+1/gamma)*v(k)*(G(k,:)'*G(k,:));
        assert(norm(A-A','fro')<1e-10);
        [~,failed]=chol((A+A')/2);
        assert(~failed);
        least=min(least,min(eig((A+A')/2)));
    end
    B=100+1e-5-sum(v);
    assert(B>0 && least>1e-10);
    L=chol(M);
    for j=1:N
        H=squeeze(t.d(i,:,:))+double(t.sizes(j))/28000*squeeze(t.a(i,:,:));
        p=reshape(t.p(i,j,:),[],1);
        assert(abs(sum(p)-B)<1.e-10);
        T=M+H'*(p.*H);
        assert(norm(T-T','fro')<1e-10);
        R=chol((T+T')/2);
        z=2*sum(log2(diag(R)./diag(L)));
        slope=sum(abs(H/R).^2,2);
        surplus=(B*max(slope)-p.'*slope)/log(2);
        assert(surplus>-1.e-9);
        U(i,j)=z+max(0,surplus);
        err=max(err,abs([z,max(0,surplus)]-reshape(t.limits(i,j,:),1,[])));
    end
end
assert(all(err<1e-9));
out=struct('minimum_eigenvalue',least,'means',mean(U,1),'maximum_errors',err,'count',numel(U));
end
