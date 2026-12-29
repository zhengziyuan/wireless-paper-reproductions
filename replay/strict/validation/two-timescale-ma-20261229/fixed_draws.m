function out=fixed_draws(job,config)
% 1,000 channels with per-channel stopping. Paged array products leave the
% QT and spectral QCQP unchanged. Each page keeps its own first stop.
spec=config.benchmark_solver;
assert(spec.maximum_iterations==1500 && spec.fractional_tolerance==5e-5);
assert(spec.bisection_tolerance==1e-12 && spec.spectral_zero_tolerance==1e-12);
n=job.N;m=job.M;k=job.kappa;P=job.power;
assert(P==1 && n>=m && ismember(n,[4 6 8]));
assert(~any(isfield(job,{'initial_positions','estimated_geometry','antenna_position_error'})));
v=config.antenna_factorization.(matlab.lang.makeValidName(num2str(n)));
assert(v(1)==2 && v(2)==n/2);
j=(0:n-1)';t=[floor(j/(n/2))-.5,mod(j,n/2)-(n/2-1)/2]/2;
d=job.geometry.distances_m(:);el=job.geometry.elevation(:);az=job.geometry.azimuth(:);
a=exp(2i*pi*t*[cos(el).*sin(az),sin(el)]');
beta=1e-4*d.^(-2.8);
z=permute(complex(job.nlos_re,job.nlos_im),[2 3 1]);
assert(isequal(size(z),[n,m,1000]));
H=(a.*sqrt(beta*k/(k+1))'+z.*sqrt(beta/(k+1))')./sqrt(1e-11);
out.FPA_ZF=zf(H,P,spec);
out.FPA_MRT=qt(H,P,spec,true,config.verification_tolerance);
out.FPA_OPT=qt(H,P,spec,false,config.verification_tolerance);
end

function z=main_diag(Y)
m=size(Y,1);
Z=reshape(Y,m*m,[]);
z=reshape(Z(1:m+1:end,:),m,1,[]);
end

function W=unitcols(W)
W=W./sqrt(sum(abs(W).^2,1));
end

function s=rate(Y)
u=abs(main_diag(Y)).^2;
s=reshape(sum(log2(1+u./(sum(abs(Y).^2,2)-u+1)),1),1,[]);
end

function out=zf(H,P,spec)
[n,m,b]=size(H);
W=zeros(n,m,b,'like',H);
for i=1:b
    h=H(:,:,i);v=h/(h'*h);W(:,:,i)=v./vecnorm(v,2,1);
end
y=pagemtimes(H,'ctranspose',W,'none');
cost=1./abs(main_diag(y)).^2;
lo=zeros(1,1,b);hi=P+max(cost,[],1);
for j=1:120
    active=(hi-lo)>spec.bisection_tolerance;
    if ~any(active,'all'),break;end
    mid=(lo+hi)./2;
    big=sum(max(mid-cost,0),1)>P;
    lo(~big & active)=mid(~big & active);
    hi(big & active)=mid(big & active);
end
assert(~any((hi-lo)>spec.bisection_tolerance,'all'));
power=max(lo-cost,0);
W=W.*permute(sqrt(power),[2 1 3]);
values=rate(pagemtimes(H,'ctranspose',W,'none'));
out=struct('samples',values,'mean',mean(values),'caps',0,'longest',0,'steps',0, ...
    'power_excess',max(0,max(sum(abs(W).^2,[1 2]),[],'all')-P),'max_decrease',0);
end

function X=qcqp(q,b,P,tol)
energy=sum(abs(b).^2,2);
null=q==0;
den=q; den(null)=1;
unconstrained=b./den;
unconstrained=unconstrained.*(~null);
bad=any(null & energy>tol^2,1) | sum(abs(unconstrained).^2,[1 2])>P;
X=unconstrained;
if ~any(bad,'all'),return;end
ix=find(bad);
Q=q(:,:,ix);E=energy(:,:,ix);
lo=zeros(1,1,numel(ix));hi=ones(size(lo));
for n=1:120
    large=sum(E./(Q+hi).^2,1)>P;
    if ~any(large,'all'),break;end
    hi(large)=hi(large)*2;
end
assert(~any(sum(E./(Q+hi).^2,1)>P,'all'));
for n=1:120
    todo=hi-lo>tol*max(1,hi);
    if ~any(todo,'all'),break;end
    mid=(lo+hi)./2;
    big=sum(E./(Q+mid).^2,1)>P;
    lo(big & todo)=mid(big & todo);
    hi(~big & todo)=mid(~big & todo);
end
assert(~any(hi-lo>tol*max(1,hi),'all'));
X(:,:,ix)=b(:,:,ix)./(Q+hi);
end

function out=qt(H,P,spec,mrt,tolerance)
[n,m,b]=size(H);
V=unitcols(H);
W=V.*sqrt(P/m);
Z=pagemtimes(H,'ctranspose',W,'none');
if mrt,HV=pagemtimes(H,'ctranspose',V,'none');end
idx=1:b;
values=rate(Z);
steps=zeros(1,b);
excess=0;decrease=0;
for it=1:spec.maximum_iterations
    total=sum(abs(Z).^2,2)+1;
    direct=main_diag(Z);
    signal=abs(direct).^2;
    mu=signal./(total-signal);
    eta=direct./total;
    coeff=(1+mu).*abs(eta).^2;
    if mrt
        B=HV(:,:,idx);
        q=permute(sum(coeff.*abs(B).^2,1),[2 1 3])./log(2);
        rhs=(1+mu).*real(conj(eta).*main_diag(B))./log(2);
        amp=qcqp(q,rhs,P,spec.bisection_tolerance);
        W=V(:,:,idx).*permute(amp,[2 1 3]);
    else
        G=H(:,:,idx);
        Q=pagemtimes(G.*permute(coeff,[2 1 3]),'none',G,'ctranspose')./log(2);
        B=G.*permute((1+mu).*eta,[2 1 3])./log(2);
        U=zeros(size(Q),'like',Q);lam=zeros(n,1,numel(idx));
        for j=1:numel(idx)
            [u,D]=eig((Q(:,:,j)+Q(:,:,j)')/2);
            U(:,:,j)=u;lam(:,1,j)=real(diag(D));
        end
        assert(all(min(lam,[],1)>=-spec.spectral_zero_tolerance*max(max(lam,[],1),1),'all'));
        lam(lam<0)=0;
        projected=pagemtimes(U,'ctranspose',B,'none');
        W=pagemtimes(U,qcqp(lam,projected,P,spec.bisection_tolerance));
    end
    excess=max(excess,max(sum(abs(W).^2,[1 2]),[],'all')-P);
    Z=pagemtimes(H(:,:,idx),'ctranspose',W,'none');
    after=rate(Z);before=values(idx);
    assert(all(isfinite(after)) && all(after>=before-tolerance));
    decrease=max(decrease,max(before-after));
    done=(after-before)./abs(before)<spec.fractional_tolerance;
    steps(idx)=it;
    values(idx)=after;
    idx=idx(~done);
    if isempty(idx),break;end
    Z=Z(:,:,~done);
end
out=struct('samples',values,'mean',mean(values),'caps',numel(idx),'steps',sum(steps), ...
    'longest',max(steps),'power_excess',excess,'max_decrease',decrease);
end
