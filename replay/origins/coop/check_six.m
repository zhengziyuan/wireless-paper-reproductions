function report=check_six(layout,files)
% Replay recovered-layout simulations using base MATLAB.
% check_six() reconstructs the geometry. Passing a MAT built by shared.py
% checks both that reconstruction and the identical geometry used in Python.
if nargin<1
    layout='';
end
if nargin<2
    root=fileparts(mfilename('fullpath'));
    items=dir(fullfile(root,'results','*','batch-*.json'));
    files=cellfun(@fullfile,{items.folder},{items.name},'UniformOutput',false);
end
assert(~isempty(files))
stats=zeros(2,7);
common=~isempty(layout);
if common
    bank=load(layout);
end
count=0;
ids=zeros(2,157);
err=0;
for f=1:numel(files)
    q=jsondecode(fileread(files{f}));
    if isstruct(q) && isscalar(q) && isfield(q,'rows')
        q=q.rows;
    end
    for r=1:numel(q)
        row=q(r);
        cfg=row.settings;
        z=six_links(cfg);
        id=1+row.id;
        s=1+double(cfg.signed);
        assert(ids(s,id)==0)
        ids(s,id)=1;
        methods=fieldnames(row.methods);
        if common
            key=sprintf('p%d_%d_%d',cfg.signed,round(100*cfg.single),cfg.cells);
            exact=bank.(key);
            for k=fieldnames(exact)'
                a=z.(k{1}); b=exact.(k{1});
                assert(isequal(size(a),size(b)))
                err=max(err,max(abs(a-b),[],'all'));
            end
        end
        for i=1:numel(methods)
            name=methods{i};
            count=count+1;
            deltas=verify(row,name,z);
            stats(1,:)=max(stats(1,:),deltas);
            if common
                deltas=verify(row,name,exact);
                stats(2,:)=max(stats(2,:),deltas);
            end
        end
    end
end
assert(count>0)
report=struct('points',sum(ids,'all'),'methods',count,'geometry_max',err,...
    'standalone',stats(1,:),'shared',stats(2,:),'has_shared',common);
assert(err<1e-5)
assert(max(stats(1,:))<5e-4)
if common
    assert(max(stats(2,:))<1e-6)
end
end

function diffs=verify(row,name,x)
r=row.methods.(name);
s=row.settings;
J=size(x.d,1);
N=size(x.d,3);
M=s.cells;
K=10^(s.leo_db/10);
A=10^(s.ground_db/10);
ap=startsWith(name,'AP');
tts=contains(name,'TTS');
if endsWith(name,'NoRIS')
    phi=ones(6,M);
    rv=0;
else
    if endsWith(name,'PA')
        angles=row.methods.AP_AO.angles;
    elseif endsWith(name,'Route')
        angles=row.methods.AP_Route.angles;
    else
        angles=r.angles;
    end
    phi=exp(1i*angles);
    rv=.004/(1+A);
end
assert(isequal(size(phi),[6,M]))
c=reshape(r.coeff,J,6);
rho=r.rho(:);
weights=r.t(:);
assert(min(c,[],'all')>=0 && min(rho)>=0 && min(weights)>=0)
assert(abs(sum(rho)-1)<1e-8 && abs(sum(weights)-1)<1e-8)
assert(numel(weights)==6 && numel(rho)==J+1)
offset=zeros(6,1);
surf=sqrt(rv*A)*phi.*x.r;
for u=1:6
    v=x.gr(u,:)*sqrt(x.gr_gain(u)*1000/1001);
    y=x.gd(u)*sqrt(x.gn(u)*1000/1001);
    diffuse=x.gn(u)/1001+rv*sum(abs(v).^2)+x.gr_gain(u)/1001*M*rv*(A+1);
    offset(u)=1+diffuse+abs(y+v*surf(u,:).')^2;
end
price=weights./offset;
sig=zeros(6,1);
allpower=offset;
watts=zeros(J,1);
leak=0;
fraction=0;
for j=1:J
    H=zeros(N,6);
    Q=zeros(N,N,6);
    fourth=zeros(6,1);
    T=x.ng(j)/(K+1)*(eye(N)+K*x.t(j,:).'*conj(x.t(j,:)));
    R=rho(1)*T/s.limit+rho(1+j)*eye(N)/s.power;
    for u=1:6
        w=surf(u,:).';
        G=reshape(x.a(j,u,:),N,1)*reshape(x.b(j,u,:),1,M)*sqrt(K*x.nr(j,u)/(K+1));
        h=reshape(x.d(j,u,:),N,1)*sqrt(K*x.nn(j,u)/(K+1))+G*w;
        H(:,u)=h;
        B=rv*(G*G');
        f=(x.nn(j,u)+x.nr(j,u)*M*rv*(A+1))/(K+1);
        Q(:,:,u)=h*h'+B+f*eye(N);
        R=R+price(u)*Q(:,:,u);
        if tts
            % Conditional fourth moment after conditioning on the RIS-user field.
            e=real(h'*h+trace(B));
            e2=e^2+norm(B,'fro')^2+2*real(h'*B*h);
            varG=x.nr(j,u)/(K+1);
            cov=varG*rv*real(trace(B)+2*h'*G*w);
            f2=f^2+varG^2*M*rv^2*(2*A+1);
            fourth(u)=e2+2*(N+1)*(e*f+cov)+N*(N+1)*f2;
        end
    end
    if ap
        V=R\H;
        V=V./vecnorm(V);
    else
        V=H;
    end
    for u=1:6
        if tts
            W=Q(:,:,u);
            desired=real(trace(W))^2;
        else
            W=V(:,u)*V(:,u)';
            desired=abs(H(:,u)'*V(:,u))^2;
        end
        watts_ju=real(trace(W));
        gt_ju=real(sum(conj(T).*W,'all'));
        other=real(reshape(sum(conj(Q).*W,[1 2]),6,1));
        if tts
            other(u)=fourth(u);
        end
        price_ju=price.'*other+rho(1)*gt_ju/s.limit+rho(j+1)*watts_ju/s.power;
        fraction=max(fraction,price(u)*desired/price_ju);
        allpower=allpower+c(j,u)*other;
        sig(u)=sig(u)+c(j,u)*desired;
        watts(j)=watts(j)+c(j,u)*watts_ju;
        leak=leak+c(j,u)*gt_ju;
    end
end
sinr=sig./(allpower-sig);
bound=fraction/(1-fraction);
assert(all(isfinite(sinr)) && min(sinr)>0 && bound>0)
diffs=[max(abs(sinr-r.sinr(:))),abs(min(sinr)-r.value),abs(r.upper-bound),...
    max(abs(watts-r.power(:))),abs(leak-r.gt),max(0,max(watts)-s.power),max(0,leak-s.limit)];
end
