function out=user_arrays(N,geometry,c,mode)
% Figure 17. Run each estimated geometry independently in antenna order.
% geometry is a vector of structures with distances, elevation and azimuth.
% The coordinate solver needs ma_exact_coordinate.m on the search path.
assert(ismember(N,[4 6]) && ismember(string(mode),["MRT" "ZF"]));
assert(c.maximum_AO_iterations==10000 && c.fractional_increase_threshold==5e-5);
assert(strcmp(c.matlab_convex_solver,'certified_exact_2d'));
assert(strcmp(c.interpretations.mrt_curvature,'equation_29a_max_eigenvalue'));
assert(strcmp(c.interpretations.zf_spacing,'P5n_with_equation_30_spacing'));
assert(c.convex_solver.options.objective_gap_absolute_tolerance==1e-10);
assert(c.convex_solver.options.objective_gap_relative_tolerance==1e-10);
assert(c.convex_solver.options.interior_newton_iteration_budget==100);
assert(c.convex_solver.options.interior_gradient_tolerance==1e-12);
assert(c.verification_tolerance==1e-6);
M=N-1;B=numel(geometry);
assert(B>=1 && B<=250);
c.region_upper=[2;N/2];c.region_lower=-c.region_upper;
c.minimum_distance=.5;
D=zeros(M,2,B);beta=zeros(M,B);
for i=1:B
    v=geometry(i);
    theta=v.elevation(:);phi=v.azimuth(:);
    D(:,:,i)=[cos(theta).*sin(phi) sin(theta)];
    beta(:,i)=(1e-4*v.distances_m(:).^(-2.8))/1e-11;
end
assert(all(isfinite(beta(:))) && all(beta(:)>0) && all(isfinite(D(:))));
[y,x]=ndgrid(((0:N/2-1)-(N/2-1)/2)/2,[-.25 .25]);
T=repmat([x(:),y(:)],1,1,B);
if strcmp(mode,'MRT'),func=@mrt_rows;else,func=@zf_rows;end
stage=func(T,0,D,beta);
f=stage.f;
rows=1:B;
moves=zeros(N,2,B,32);
moves(:,:,:,1)=T;
obj=zeros(B,32);obj(:,1)=f';
diagnostic=zeros(5,B);
out=cell(1,B);
for it=1:c.maximum_AO_iterations
    old=f;
    for k=1:N
        s=func(T,k,D,beta);
        if k==1
            assert(max(abs(old-s.f))<1e-8);
        else
            diagnostic=record(diagnostic,rows,s.f-prev,inc);
        end
        prev=s.f;
        [dx,dy,inc,recheck,gap,primal]=minor_step(T,k,c,mode,s);
        diagnostic(1,rows)=diagnostic(1,rows)+recheck;
        diagnostic(2,rows)=max(diagnostic(2,rows),gap);
        diagnostic(3,rows)=max(diagnostic(3,rows),primal);
        T(k,1,:)=T(k,1,:)+reshape(dx,1,1,[]);
        T(k,2,:)=T(k,2,:)+reshape(dy,1,1,[]);
    end
    stage=func(T,0,D,beta);
    f=stage.f;
    diagnostic=record(diagnostic,rows,f-prev,inc);
    if it==size(moves,4)
        next=min(2*it,c.maximum_AO_iterations+1);
        moves(N,2,numel(rows),next)=0;obj(numel(rows),next)=0;
    end
    moves(:,:,:,it+1)=T;obj(:,it+1)=f';
    stop=(f-old)./abs(old)<c.fractional_increase_threshold;
    for r=find(stop | it==c.maximum_AO_iterations)
        v=rows(r);a=diagnostic(:,v);
        out{v}=struct('sweeps',it,'fallback',a(1),'gap_ratio',a(2),'primal_ratio',a(3), ...
            'min_increment',a(4),'min_slack',a(5),'converged',logical(stop(r)), ...
            'positions',reshape(moves(:,:,r,1:it+1),N,2,it+1),'objective',obj(r,1:it+1));
    end
    if all(stop) || it==c.maximum_AO_iterations,break;end
    if any(stop)
        rows=rows(~stop);f=f(~stop);
        T=T(:,:,~stop);D=D(:,:,~stop);beta=beta(:,~stop);
        moves=moves(:,:,~stop,:);obj=obj(~stop,:);
    end
end
end

function z=record(z,rows,actual,predicted)
assert(all(isfinite(actual)) && all(isfinite(predicted)));
z(4,rows)=min(z(4,rows),actual);
z(5,rows)=min(z(5,rows),actual-predicted);
assert(all(z(4:5,rows)>=-1e-6,'all'));
end

function s=mrt_rows(T,k,D,gain)
[N,~,B]=size(T); M=size(D,1); w=2*pi;
H=exp(1i*w*pagemtimes(T,'none',D,'transpose'));
G=pagemtimes(H,'transpose',conj(H),'none');
gg=reshape(gain,M,1,B);
pair=(gg.*permute(gg,[2 1 3])).*(1-eye(M))/101^2;
den=N*sum(gain,1)+reshape(sum(pair.*(1e4*abs(G).^2+201*N),2),M,B);
wanted=gain.^2*(N^2+N*201/101^2);
s.f=sum(log2(1+wanted./den),1);
if k==0,return;end
a=H(k,:,:);
one=permute(a,[2 1 3]).*conj(a);
v=wanted./(log(2)*den.*(wanted+den));
scale=1e4*pair;
slopes=-2*w*scale.*imag(conj(G).*one);
x=D(:,1,:);x=x-permute(x,[2 1 3]);
y=D(:,2,:);y=y-permute(y,[2 1 3]);
s.gx=-sum(v.*reshape(sum(slopes.*x,2),M,B),1);
s.gy=-sum(v.*reshape(sum(slopes.*y,2),M,B),1);
h=scale.*abs(G-one);
s.q=2*w^2*sum(v.*bound(h,x,y,M,B),1);
s.base=[];
end

function l=bound(weights,x,y,M,B)
xx=reshape(sum(weights.*x.^2,2),M,B);
xy=reshape(sum(weights.*abs(x.*y),2),M,B);
yy=reshape(sum(weights.*y.^2,2),M,B);
l=(xx+yy+hypot(xx-yy,2*xy))/2;
end

function s=zf_rows(T,k,D,gain)
[N,~,B]=size(T); M=size(D,1); w=2*pi; alpha=100/101;
H=exp(1i*w*pagemtimes(T,'none',D,'transpose'));
eta=gain*((N-M)/M);
if k
    u=H(k,:,:);H(k,:,:)=0;
end
cov=eye(M)/101+(alpha/N)*pagemtimes(H,'ctranspose',H,'none');
V=hermitian_inverse(cov);
flat=reshape(V,M*M,B);
main=real(flat(1:M+1:end,:));
if k==0
    s.f=sum(log2(1+eta./main),1);
    return;
end
Y=(N/M)*eye(M)+alpha*V;
uy=pagemtimes(u,Y);
a=real(sum(uy.*conj(u),2));
Q=complex(zeros(M,M,B));r=zeros(M,B);
for m=1:M
    col=V(:,m,:);
    X=reshape(main(m,:),1,1,B).*Y-alpha*pagemtimes(col,'none',col,'ctranspose');
    X=(X+permute(conj(X),[2 1 3]))/2;
    top=zeros(1,1,B);
    for j=1:B
        top(j)=max(real(eig(X(:,:,j))));
    end
    ux=pagemtimes(u,X);
    b=real(sum(ux.*conj(u),2));
    assert(min(b(:))>0);
    r(m,:)=reshape(a./b,1,[]);
    Q(m,:,:)=2./b.*(uy-a./b.*(ux-top.*u));
end
s.f=sum(log2(1+eta.*r),1);
s.base=r+1./eta;
g=-w*pagemtimes(imag(conj(Q).*u),D);
s.gx=reshape(g(:,1,:),M,B);s.gy=reshape(g(:,2,:),M,B);
s.q=w^2*bound(abs(Q),permute(D(:,1,:),[2 1 3]),permute(D(:,2,:),[2 1 3]),M,B);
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

function [x,y,inc,rare,gap,primal]=minor_step(T,k,c,mode,s)
% Find a candidate and certify optimality on the original polygon.
% A failure of any fast test sends the entry to the full scalar solver.
[N,~,B]=size(T); L=N+3;
tx=reshape(T(:,1,:),N,B);ty=reshape(T(:,2,:),N,B);
px=tx(k,:);py=ty(k,:);
tx(k,:)=[];ty(k,:)=[];
u=tx-px;v=ty-py;d=hypot(u,v);
assert(min(d(:))>=.5-1e-6 && min(s.q(:))>0);
nx=[repmat([-1;0;1;0],1,B);u./d];
ny=[repmat([0;-1;0;1],1,B);v./d];
rhs=[2+px;N/2+py;2-px;N/2-py;(d.^2-.25)./(2*d)];
epsp=2e-12*max(1,max(abs(rhs),[],1));
tol=1e-10*max(1,abs(s.f));
if strcmp(mode,'MRT')
    x=s.gx./s.q;y=s.gy./s.q;
else
    [x,y]=free_step(s);
end
[exceed,face]=max(nx.*x+ny.*y-rhs,[],1);
j=face+(0:B-1)*L;
a=reshape(nx(j),1,B);b=reshape(ny(j),1,B);h=reshape(rhs(j),1,B);
hit=exceed>0;
if any(hit)
    if strcmp(mode,'MRT')
        x=x-a.*max(0,exceed);y=y-b.*max(0,exceed);
    else
        [x(hit),y(hit)]=line_step(x(hit),y(hit),a(hit),b(hit),h(hit), ...
                s.gx(:,hit),s.gy(:,hit),s.q(:,hit),s.base(:,hit));
    end
end
[inc,gx,gy]=evaluate_step(s,x,y);
% For all feasible z and lambda >= 0,
% grad'*(z-x) <= lambda*(h-normal'*x) + support_box(grad-lambda*normal).
lambda=max(0,a.*gx+b.*gy).*hit;
upper=lambda.*(h-a.*x-b.*y)+abs(gx-lambda.*a).*(2+abs(x+px))+ ...
      abs(gy-lambda.*b).*(N/2+abs(y+py));
gap=max(0,upper)./tol;
primal=max(0,max(nx.*x+ny.*y-rhs,[],1))./epsp;
rare=~isfinite(inc+upper+primal) | gap>.15 | primal>1 | inc < -1e-13;
% A second active face may close the normal cone at a vertex.
% Only use this shortcut after a primal and global objective certificate.
miss=rare & hit & primal>1;
if any(miss)
    [~,extra]=max(nx.*x+ny.*y-rhs,[],1);
    ii=extra+(0:B-1)*L;
    e=reshape(nx(ii),1,B);f=reshape(ny(ii),1,B);
    k2=reshape(rhs(ii),1,B);
    det=a.*f-b.*e;
    miss=miss & abs(det)>1e-8;
    det(~miss)=1;
    qx=(h.*f-k2.*b)./det;
    qy=(k2.*a-h.*e)./det;
    qx(~miss)=0;qy(~miss)=0;
    [gain,dx,dy]=evaluate_step(s,qx,qy);
    aa=max(0,(dx.*f-dy.*e)./det);
    bb=max(0,(a.*dy-b.*dx)./det);
    ex=aa.*abs(h-a.*qx-b.*qy)+bb.*abs(k2-e.*qx-f.*qy)+...
       abs(dx-aa.*a-bb.*e).*(2+abs(qx+px))+abs(dy-aa.*b-bb.*f).*(N/2+abs(qy+py));
    pv=max(0,max(nx.*qx+ny.*qy-rhs,[],1))./epsp;
    keep=miss & isfinite(gain+ex+pv) & gain>=-1e-13 & ex<=.15*tol & pv<=1;
    x(keep)=qx(keep);y(keep)=qy(keep);
    gap(keep)=ex(keep)./tol(keep);primal(keep)=pv(keep);inc(keep)=gain(keep);
    rare(keep)=false;
end
for i=find(rare)
    if strcmp(mode,'MRT')
        [step,cert]=ma_exact_coordinate(T(:,:,i),c,k,mode,[s.gx(i);s.gy(i)],s.q(i),[],[],[],s.f(i));
    else
        [step,cert]=ma_exact_coordinate(T(:,:,i),c,k,mode,[],[],s.base(:,i),[s.gx(:,i) s.gy(:,i)],s.q(:,i),s.f(i));
    end
    x(i)=step(1);y(i)=step(2);inc(i)=cert.minorant_increment;
    gap(i)=cert.global_objective_gap_upper_bound/tol(i);
    primal(i)=cert.maximum_normalized_constraint_violation/epsp(i);
end
assert(all(isfinite(x+y+inc)) && max(gap)<=1 && max(primal)<=1);
end

function [inc,gx,gy]=evaluate_step(s,x,y)
change=s.gx.*x+s.gy.*y-.5*s.q.*(x.^2+y.^2);
gx=s.gx-s.q.*x;gy=s.gy-s.q.*y;
if isempty(s.base)
    inc=change;
else
    r=s.base+change;
    inc=sum(log1p(max(-1,change./s.base)),1)/log(2);
    inc(any(r<=0,1))=-Inf;
    gx=sum(gx./r,1)/log(2);gy=sum(gy./r,1)/log(2);
end
end

function [x,y]=free_step(s)
x=zeros(size(s.f));y=x;
for it=1:12
    change=s.gx.*x+s.gy.*y-.5*s.q.*(x.^2+y.^2);
    r=s.base+change;
    bad=any(r<=0,1);
    if any(bad)
        x(bad)=x(bad)/2;y(bad)=y(bad)/2;continue;
    end
    px=(s.gx-s.q.*x)./r;py=(s.gy-s.q.*y)./r;
    gx=sum(px,1);gy=sum(py,1);
    if max(max(abs(gx),abs(gy)))<1e-12,break;end
    curv=sum(s.q./r,1);
    aa=curv+sum(px.^2,1);ab=sum(px.*py,1);bb=curv+sum(py.^2,1);
    determinant=aa.*bb-ab.^2;assert(all(determinant>0));
    tx=x+(gx.*bb-gy.*ab)./determinant;
    ty=y+(gy.*aa-gx.*ab)./determinant;
    value=sum(log1p(change./s.base),1);
    for j=1:18
        step=s.gx.*tx+s.gy.*ty-.5*s.q.*(tx.^2+ty.^2);
        trial=sum(log1p(max(-1,step./s.base)),1);
        fail=any(s.base+step<=0,1) | ~isfinite(trial) | trial<value-1e-14;
        if ~any(fail),break;end
        tx(fail)=(x(fail)+tx(fail))/2;ty(fail)=(y(fail)+ty(fail))/2;
    end
    tx(fail)=x(fail);ty(fail)=y(fail);
    x=tx;y=ty;
end
end

function [x,y]=line_step(x,y,a,b,h,gx,gy,q,base)
% Tangent direction (-b,a) on a normalized active face.
t=a.*y-b.*x;
p=gx.*(-b)+gy.*a;
z=base+(a.*gx+b.*gy).*h-.5*q.*h.^2;
for j=1:10
    r=z+p.*t-.5*q.*t.^2;
    fail=any(r<=0,1);
    r(r<=0)=1;
    g=(p-q.*t)./r;df=sum(g,1);
    if max(abs(df))<1e-12,break;end
    next=t+df./sum(q./r+g.^2,1);
    next(fail)=t(fail)/2;
    t=next;
end
x=h.*a-b.*t;y=h.*b+a.*t;
end

