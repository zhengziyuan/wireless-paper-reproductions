function out=check_upper(file)
% Rebuild the tangent and the six phase-majorizing PSD inequalities.
t=load(file);
assert(isequal(size(t.d),[500 6 16]) && isequal(size(t.base),[500 25 16]));
assert(isequal(size(t.g),[500 10 16]) && isequal(size(t.mult),[500 25 6]));
assert(min(t.price,[],'all')>0);
gamma=10^.3-1e-5;
N=numel(t.sizes);limits=zeros(500,N);minimum=inf;
factors=[1,2,4,8];
for i=1:500
    G=squeeze(t.g(i,:,:));v=t.price(i,:);
    S=eye(16)+G'*diag(v)*G;
    S=(S+S')/2;
    for j=1:10
        Q=S-(1+1/gamma)*v(j)*(G(j,:)'*G(j,:));
        assert(norm(Q-Q','fro')<1e-10);
        [~,bad]=chol((Q+Q')/2);
        assert(~bad);
    end
    R=chol(S);
    power=100+1e-5-sum(v);assert(power>0);
    A=zeros(26,16,6);
    for j=1:6
        A(:,:,j)=[reshape(t.d(i,j,:),1,[]);reshape(t.mult(i,:,j),25,1).*squeeze(t.base(i,:,:))]/R;
    end
    for j=1:N
        M=A;
        M(2:end,:,:)=double(t.sizes(j))/28000.*M(2:end,:,:);
        F=reshape(permute(M,[1,3,2]),[],16);
        P=F'*F/6;
        [V,L]=eig((P+P')/2,'vector');
        [d,idx]=sort(real(L));
        V=V(:,idx);
        coherent=max(sum(abs(reshape(F*V(:,end),26,6)),1).^2);
        y=factors(double(t.choice(i,j))+1)*max(0,d);
        y(end)=coherent;
        w=1./(1+power*y);
        leverage=zeros(6,1);
        for k=1:6
            B=M(:,:,k)*V;
            T=(B.*w.')*B';
            T=(T+T')/2;
            diagval=sum(abs(T),2);
            assert(min(diagval)>0);
            normalized=T./(sqrt(diagval)*sqrt(diagval).');
            eta=max(eig((normalized+normalized')/2))+1e-10;
            minimum=min(minimum,eta);
            [~,bad]=chol(diag(eta*diagval)-T);
            assert(~bad && eta>0 && eta<1+1e-8);
            leverage(k)=eta*sum(diagval);
        end
        limits(i,j)=(sum(w-1-log(w))+power*max(leverage))/log(2);
    end
end
gap=max(abs(limits-t.ref),[],'all');
assert(gap<1e-8);
out=struct('errors',gap,'means',mean(limits,1),'minimum',minimum,'count',numel(limits));
end
