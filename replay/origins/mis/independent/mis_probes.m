function test=mis_probes(code)
%MIS_PROBES Check the offset factorization, derivative and support lower bound.
g=mis_layout(code);
rng0=RandStream('mt19937ar','Seed',g.seed+901);
Z=exp(2i*pi*rand(rng0,g.M+g.N,4));
[a,id,h]=mis_scan(g,Z);
err=zeros(1,6);
for j=1:size(Z,2)
    z=Z(:,j);
    P=repmat(z(1:g.M),1,g.D);
    for k=1:g.D
        ids=g.cells(:,k);
        if g.N
            P(ids,k)=P(ids,k).*z(g.M+1:end);
        end
    end
    fields=g.A*P;
    ie=(1:g.L)'+g.L*(id(:,j)-1);
    delta1=fields(ie)-h(:,j);
    delta2=max(abs(fields),[],2)-a(:,j);
    err(1)=max([err(1);abs(delta1(:));abs(delta2(:))]);
    [am,B,sel,J]=mis_tangent(g,z);
    x=randn(rng0,size(z));
    x=x/norm(x);
    d=1e-5;
    [fp,~,~,Jp]=mis_tangent(g,z.*exp(1i*d*x),sel);
    [fm,~,~,Jm]=mis_tangent(g,z.*exp(-1i*d*x),sel);
    approx=(g.K/g.M^2)*(fp.^2-fm.^2)/(2*d);
    err(2)=max([err(2);abs(J*x-approx)]);
    w=rand(rng0,g.L,1);w=w/sum(w);
    H=mis_hessian(g,am,B,sel,w);
    err(6)=max([err(6);norm(H*x-(Jp-Jm).'*w/(2*d));norm(H-H.','fro')]);
    tau=1.1;
    C=tau+w.'*B;
    y=exp(-1i*angle(C)).';
    pred=am+real(B*(y-1))+tau*sum(real(y)-1);
    exact=mis_tangent(g,z.*y,sel);
    err(3)=max([err(3);pred-exact]);
    err(4)=max(err(4),abs(w.'*pred-(am.'*w+sum(abs(C)-real(C)))));
    R=randn(rng0,g.L,1);
    aux=@(v) am.'*v+sum(abs(tau+v.'*B)-real(tau+v.'*B));
    err(5)=max(err(5),abs((aux(w+d*R)-aux(w-d*R))/(2*d)-R.'*(pred-tau*sum(real(y)-1))));
end
assert(err(1)<1e-9 && err(2)<1e-7 && err(3)<1e-10 && err(4)<1e-10 && err(5)<1e-5 && err(6)<1e-7)
test=struct('code',code,'max_errors',err);
end
