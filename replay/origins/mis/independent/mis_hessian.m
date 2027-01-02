function H=mis_hessian(g,a,B,id,v)
%MIS_HESSIAN Real, weighted angular Hessian for chosen displacements.
% Each illuminated product contributes one mixed phase derivative to the
% first-layer / sliding-layer block, in addition to the common Gram term.
u=a.*v;
G=real(B'*(v.*B))-diag(u.'*real(B));
if g.N
    ix=g.cells(:,id).';
    j=g.M+(1:g.N);
    block=accumarray([ix(:),reshape(repmat(1:g.N,g.L,1),[],1)],...
        reshape(u.*real(B(:,j)),[],1),[g.M,g.N]);
    G(1:g.M,j)=G(1:g.M,j)-block;
    G(j,1:g.M)=G(j,1:g.M)-block.';
end
H=(2*g.K/g.M^2)*G;
end
