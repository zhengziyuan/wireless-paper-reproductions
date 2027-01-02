function [a,id,h]=mis_scan(g,z)
%MIS_SCAN Compute every displacement by an overlapped-cell correction.
P=z(1:g.M,:);
F=g.A*P;
if g.N>0
    n=size(z,2);
    T=reshape(z(g.M+1:end,:),g.N,1,n)-1;
    V=reshape(P(g.cells(:),:),g.N,g.D,n).*T;
    V=reshape(g.local*reshape(V,g.N,[]),g.L,g.D,n);
    W=reshape(F,g.L,1,n)+g.origin.*V;
    [a,id]=max(abs(W),[],2);
    a=reshape(a,g.L,n);
    id=reshape(id,g.L,n);
    if nargout>2
        ix=g.rows+g.L*(id-1+g.D*(0:n-1));
        h=reshape(W(ix),g.L,n);
    end
else
    a=abs(F);
    id=ones(size(F));
    h=F;
end
end
