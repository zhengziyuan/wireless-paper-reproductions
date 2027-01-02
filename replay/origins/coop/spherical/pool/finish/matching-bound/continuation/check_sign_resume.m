function out = check_sign_resume(root)
%CHECK_SIGN_RESUME Verify saved MR-TTS controls with base MATLAB.
% From this folder call check_sign_resume or check_sign_resume('new-data').
% Build the spherical fields from the case label. On each numerical active
% set solve the power equations, price unused streams, and evaluate all 150
% real derivatives. No Python installation or optimizer is needed.
here = fileparts(mfilename('fullpath'));
if nargin<1, root=here; end
saved=path;
restore=onCleanup(@()path(saved)); %#ok<NASGU>
spherical=fileparts(fileparts(fileparts(fileparts(here))));
addpath(spherical,'-begin')
ids=[compose("M%03d",[35:46 55:66].') ; compose("S%03d",(0:95).')];
assert(numel(ids)==120)
peak=zeros(1,16);
minimum=[inf inf];
counts=zeros(2,5);
for ix=1:8:120
    raw=jsondecode(fileread(fullfile(root,['freeze-' char(ids(ix)) '.json'])));
    plus=jsondecode(fileread(fullfile(root,['extra-' char(ids(ix)) '.json'])));
    assert(numel(raw)==8 && numel(plus)==8)
    for k=1:8
        id=char(ids(ix+k-1));
        z=setup_model(check_exact('physical',id));
        both={item(raw,k),item(plus,k)};
        for phase=1:2
            data=both{phase};
            assert(strcmp(data.id,id))
            runs=data.runs;
            if phase==1
                [~,ord]=sort(data.scores(:),'descend');
                assert(numel(runs)==3 && numel(ord)==64)
            end
            for n=1:numel(runs)
                s=item(runs,n);
                if phase==1, assert(s.mask==ord(n)-1); end
                counts(phase,1)=counts(phase,1)+1;
                list={s.returned};
                if ~isempty(s.trial), list{2}=s.trial; end %#ok<AGROW>
                for t=1:numel(list)
                    cmd=list{t};
                    probe=(k==1 && t==1);
                    [e,margin,meets]=check_point(z,cmd,probe);
                    assert(all(isfinite([e margin])) && all(margin>0))
                    peak=max(peak,e);
                    minimum=min(minimum,margin);
                    counts(phase,2:5)=counts(phase,2:5)+...
                        [1 probe (meets && t==1) (meets~=(cmd.grad<=5e-8))];
                end
            end
        end
    end
end
assert(counts(1,1)==360)
names={'nominal','sinr','watts','GT','fixed_dual','beta_newton','p_newton','price',...
       'power_residual','max_derivative','axis_component','sine_component',...
       'dual_gap','max_load_excess','rate','sine_central_difference'};
assert(all(peak<[2e-8 2e-8 3e-7 2e-9 2e-7 2e-8 3e-6 3e-6 ...
                2e-8 2e-8 2e-8 2e-8 2e-7 1e-8 2e-7 2e-6]),...
       'Large independent difference %s',mat2str(peak,9))
out=struct('settings',120,'controls',sum(counts(:,2)),...
           'users',6*sum(counts(:,2)),'min_margin_W',minimum(1),...
           'min_margin_GT',minimum(2),'peaks',cell2struct(num2cell(peak),names,2),...
           'rows',{{'freeze','extra'}},'counts',counts,...
           'columns',{{'returns','controls','probes','pass_gradient_returns','pass_disagreements'}});
end

function r=item(rows,index)
if iscell(rows), r=rows{index}; else, r=rows(index); end
end

function z=setup_model(model)
L=model.L;
s=model.s;
[N,J]=size(L.T);
M=s.cells;
assert(M==25 && ((N==16 && J==3) || (N==48 && J==1)))
K=10^(s.leo_db/10);
A=10^(s.ground_db/10);
rv=.004/(1+A);
r=sqrt(A*rv)*L.r;
g=sqrt(1000/1001*L.gr_gain).*L.gr;
z=struct('s',s,'N',N,'J',J,'M',M,'g',g.*r,...
         'g0',sqrt(1000/1001*L.gn).*L.gd);
z.noise=1+L.gn/1001+L.gr_gain/1001.*(sum(abs(r).^2,2)+M*rv)+rv*sum(abs(g).^2,2);
for j=1:J
    t=sqrt(K*L.ng(j)/(1+K))*L.T(:,j);
    z.Psi(:,:,j)=t*t'+L.ng(j)/(1+K)*eye(N);
    for i=1:6
        dv=L.nn(j,i)/(1+K);
        av=L.nr(j,i)/(1+K);
        U=sqrt(K*av)*L.U(:,:,i,j);
        z.d(:,i,j)=sqrt(K*dv)*L.d(:,i,j);
        z.H(:,:,i,j)=U.*r(i,:);
        B=rv*(U*U');
        r2=sum(abs(r(i,:)).^2);
        C=B+(dv+av*(r2+M*rv))*eye(N);
        z.C(:,:,i,j)=C;
        z.factor(i,j)=2*(N+1)*av*rv;
        z.c(i,j)=norm(C,'fro')^2+z.factor(i,j)*real(trace(B))+...
            N*(N+1)*av^2*rv*(2*r2+M*rv);
    end
end
end

function m=coefficients(z,angles)
v=exp(1i*angles);
assert(isequal(size(v),[6 z.M]))
g=z.g0+sum(z.g.*v,2);
m=struct('eta',z.noise+abs(g).^2,'g',g,'v',v,'D',zeros(6,6*z.J),...
         'B',zeros(6,6*z.J),'R',zeros(1+z.J,6*z.J));
for j=1:z.J
    for i=1:6
        via=z.H(:,:,i,j)*v(i,:).';
        h=z.d(:,i,j)+via;
        m.h(:,i,j)=h;
        C=z.C(:,:,i,j);
        T=h*h'+C;
        m.T(:,:,i,j)=T;
        q=real(trace(T));
        p=6*(j-1)+i;
        m.D(i,p)=q^2;
        m.B(i,p)=z.c(i,j)+2*real(h'*(C*h+z.factor(i,j)*via));
        m.R(1,p)=real(trace(z.Psi(:,:,j)*T))/z.s.limit;
        m.R(j+1,p)=q/z.s.power;
    end
    for i=1:6
        for k=1:i-1
            cross=real(trace(m.T(:,:,i,j)*m.T(:,:,k,j)));
            m.B(i,6*(j-1)+k)=cross;
            m.B(k,6*(j-1)+i)=cross;
        end
    end
end
assert(all(m.B(:)>0) && all(m.eta>0))
end

function [beta,p,a,b,upper,resid]=solve_face(m,p,beta,streams,rows)
% A positive branch is locally determined by six equal SINRs and its
% binding resources. Use Newton, holding unused powers exactly at zero.
p(~streams)=0;
for step=1:8
    G=m.D-beta*m.B;
    K=[G(:,streams) -(m.B*p+m.eta);m.R(rows,streams) zeros(nnz(rows),1)];
    residual=[G*p-beta*m.eta;m.R(rows,:)*p-1];
    assert(size(K,1)==size(K,2) && rcond(K)>1e-13)
    if norm(residual,inf)<2e-13 || step==8, break; end
    delta=-(K\residual);
    p(streams)=p(streams)+delta(1:end-1);
    beta=beta+delta(end);
end
a0=K'\[zeros(size(K,1)-1,1);1];
a=-a0(1:6);
b=zeros(numel(rows),1);
b(rows)=a0(7:end);
assert(all(a>0) && all(b(rows)>0) && all(p>=0) && max(m.R*p)<1+1e-8)
all_prices=(m.D'*a)./(m.B'*a+(a'*m.eta)*(m.R'*(b/sum(b))));
upper=max(all_prices);
resid=max([norm(residual,inf),max(abs(all_prices(streams)-beta)),...
           max(0,upper-beta),abs(sum(b)/(beta*(a'*m.eta))-1)]);
assert(resid<2e-8)
end

function grad=angles_grad(z,m,p,beta,a,b)
% Independent adjoint for angles. The stream and receiver with the same
% index both contribute to each off-diagonal term.
grad=-2*beta*a.*real(conj(m.g).*z.g.*(1i*m.v));
for j=1:z.J
    P=p(6*(j-1)+(1:6));
    for i=1:6
        h=m.h(:,i,j);
        via=h-z.d(:,i,j);
        q=real(trace(m.T(:,:,i,j)));
        u=(2*a(i)*q-b(j+1)/z.s.power)*h-b(1)/z.s.limit*z.Psi(:,:,j)*h;
        u=u-beta*a(i)*(2*z.C(:,:,i,j)*h+z.factor(i,j)*(h+via));
        u=P(i)*u;
        for k=1:6
            if k~=i
                u=u-beta*(a(i)*P(k)+a(k)*P(i))*m.T(:,:,k,j)*h;
            end
        end
        grad(i,:)=grad(i,:)+2*real((u'*z.H(:,:,i,j)).*(1i*m.v(i,:)));
    end
end
grad=reshape(grad.',[],1);
end

function [e,margin,meets]=check_point(z,x,probe)
m=coefficients(z,x.angles);
v=reshape(x.coeff,z.J,6);
p=reshape(v.',[],1);
assert(all(p>=0) && numel(p)==6*z.J)
g=m.D*p./(m.eta+m.B*p);
scaled=(1-1e-7)*p;
service=m.D*scaled./(m.eta+m.B*scaled);
load=m.R*p;
sat=z.s.power*(m.R(2:end,:)*scaled);
gt=z.s.limit*(m.R(1,:)*scaled);
margin=[z.s.power-max(sat),z.s.limit-gt];
streams=p.*sqrt(sum(m.D,1)).'>1e-8;
rows=load>=1-1e-8;
assert(nnz(streams)==x.streams && nnz(rows)==x.active)
[beta,w,a,b,upper,resid]=solve_face(m,p,min(g),streams,rows);
grad=angles_grad(z,m,w,beta,a,b);
axis=x.axis+1;
ray=sin((0:numel(grad)-1).'+.37);
ray=ray/norm(ray);
slope=grad'*ray;
fd=0;
if probe
    % Re-solve the same power face, including checks of all unused streams.
    h=1e-4;
    d=reshape(h*ray,z.M,6).';
    left=solve_face(coefficients(z,x.angles-d),w,beta,streams,rows);
    right=solve_face(coefficients(z,x.angles+d),w,beta,streams,rows);
    fd=abs((right-left)/(2*h)-slope);
end
meets=norm(grad,inf)<=5e-8;
e=[abs(min(g)-x.beta),norm(service-x.sinr(:),inf),norm(sat-x.watts(:),inf),...
   abs(gt-x.gt),abs(upper-x.dual),abs(beta-x.beta),norm(p-w,inf),...
   norm(b/sum(b)-x.price(:),inf),resid,abs(norm(grad,inf)-x.grad),...
   abs(grad(axis)-x.component),abs(slope-x.slope),abs(upper-beta),...
   max(0,max(load)-1),abs(sum(log2(1+service))-x.rate),fd];
end
