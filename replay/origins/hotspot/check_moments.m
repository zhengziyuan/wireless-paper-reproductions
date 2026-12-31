function out=check_moments(file)
% Independent moment replay from an exchange of plain numerical arrays.
x=load(file);
names=fieldnames(x);
out=struct('runs',{{}},'states',{{}});
for i=1:numel(names)
    id=names{i};q=x.(id);
    if startsWith(id,'t')
        assert(isreal(q) && all(isfinite(q),'all') && size(q,1)==50)
        r=struct('final',q(:,end).','previous',q(:,end-1).','peak',max(q,[],'all'),...
              'decreases',nnz(diff(q,1,2)<-1e-6));
        out.runs{end+1}=r;
        continue
    end
    assert(startsWith(id,'s'))
    u=q.U;k=q.K;
    assert(k+u==16)
    v=struct('users',u,'power',[],'old',[],'pairs',[],'protected',[],'cone',[],'error',[]);
    if isfield(q,'W')
        W=q.W;v.power=norm(W,'fro')^2;
        v.pairs=zeros(u,2);v.old=zeros(u,2);
        for z=1:u
            C=q.Xi_u(:,:,z);
            R=chol(C);
            m=k+z;rest=[1:m-1 m+1:16];B=q.Xi_chol_u(:,:,z);
            v.pairs(z,:)=[norm(R*W(:,m))^2 norm(R*W(:,rest),'fro')^2];
            % An upper factor and its conjugate transpose need different multiplication orders.
            v.old(z,:)=[norm(W(:,m)'*B)^2 norm(W(:,rest)'*B,'fro')^2];
        end
        beta=q.beta_S;v.protected=zeros(k,2);v.cone=Inf;
        for j=1:k
            t=q.Upsilon(j);a=q.H_u_LoS(:,j);
            amp=q.mu_S_u(j);
            b=sqrt(beta)*a'*W;
            rx=amp/(1+beta)*(abs(b).^2+sum(abs(W).^2,1));
            v.protected(j,:)=[rx(j) sum(rx([1:j-1 j+1:end]))];
            % Evaluate the literal diagonal stack, including the separate noise coordinate.
            vector=[sqrt(beta)*(conj(a).*W);sqrt(beta)*W];
            normrhs=norm([vector(:);sqrt(1+1/t)*W(:,j);sqrt((1+beta)/amp)]);
            v.cone=min(v.cone,sqrt(1+beta/t)*real(W(:,j)'*a)-normrhs);
        end
        v.error=abs(q.sum_rate-sum(log2(1+v.old(:,1)./v.old(:,2))));
    end
    out.states{end+1}=v;
end
end
