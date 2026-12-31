function report = check_extensions(root, keys)
% Independent direct checks on selected full beams and novel grid policies.
if nargin<1 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<2, keys={'p-100-30','p-6-30'}; end
geo=packet(root,'inputs','geometry');
first=packet(root,'inputs','fields-00');
second=packet(root,'inputs','fields-25');
waves=cat(1,complex(first.real,first.imag),complex(second.real,second.imag));
beamError=0; powerViolation=0; beamCount=0; movementError=0;
gradientChecks=0; gradientWorst=0;
for k=1:numel(keys)
    q=packet(root,'results',keys{k});
    c=q.setup;
    n=c.n; m=c.m;
    t=zeros(n,2);
    for i=1:n
        t(i,:)=[mod(i-1,n/2)-(n/2-1)/2, floor((i-1)/(n/2))-.5]/2;
    end
    q1=packet(root,'beam-qt',keys{k});
    names={'QT'}; beams={q1.witness}; targets=q1.mean(1);
    if isfile(fullfile(root,'beams',[keys{k} '.json']))
        w=packet(root,'beams',keys{k});
        names=[names,{'MRT','OPT'}];
        beams=[beams,{w.witness.MRT,w.witness.OPT}];
        targets=[targets,w.MRT.mean(1),w.OPT.mean(1)];
    end
    h=channels(geo,waves,t,m,1,c.kappa);
    for i=1:numel(names)
        v=beams{i};
        score=zeros(10,1);
        for j=1:10
            w=reshape(complex(v.real(j,:,:),v.imag(j,:,:)),[n,m]);
            powerViolation=max(powerViolation,norm(w,'fro')^2-c.power);
            G=h(:,:,j);
            if strcmp(names{i},'MRT')
                alpha=sum(conj(G).*w)./sum(abs(G).^2);
                assert(norm(G.*alpha-w,'fro')<1e-8);
            end
            Y=G'*w;
            D=abs(diag(Y)).^2;
            Y(1:m+1:end)=0;
            score(j)=sum(log2(1+D./(1+sum(abs(Y).^2,2))));
            beamCount=beamCount+1;
        end
        beamError=max(beamError,abs(mean(score)-targets(i)));
    end
    if isfile(fullfile(root,'refined',[keys{k} '.json']))
        policy=packet(root,'refined',keys{k});
        for name={'MRT','ZF'}
            mode=name{1};
            a=policy.(mode);
            for g=1:50
                if ~a.passed(g), continue; end
                t=reshape(a.positions(g,:,:),[n,2]);
                u=reshape(geo.folded(g,1:m,:),[m,2]);
                b=geo.gain(g,1:m);
                calc=@(v) objective(v,u,b,c.kappa,c.power,mode);
                movementError=max(movementError,abs(calc(t)-a.objective(g)));
                delta=zeros(size(t));
                for z=1:numel(t)
                    d=zeros(size(t));d(z)=1e-5;
                    delta(z)=(calc(t-2*d)-calc(t+2*d)+8*(calc(t+d)-calc(t-d)))/(12e-5);
                end
                bounds=c.aperture*[n/4,1];
                R=activeNormals(t,bounds);
                if isempty(R)
                    residual=norm(delta(:),inf);
                else
                    w=lsqnonneg(R,-delta(:));
                    residual=norm(R*w+delta(:),inf);
                end
                gradientWorst=max(gradientWorst,residual);
                gradientChecks=gradientChecks+numel(t);
            end
        end
    end
end
assert(beamError<1e-7 && powerViolation<1e-9 && movementError<1e-7 && gradientWorst<1.1e-4);
adjustments=0;
error2=zeros(1,3);
for data={'second_stage.json','contacts.json'}
    packet2=jsondecode(fileread(fullfile(root,data{1})));
    for ii=1:numel(packet2.rows)
        if iscell(packet2.rows)
            row=packet2.rows{ii};
        else
            row=packet2.rows(ii);
        end
        if ~row.certified, continue; end
        rec=packet(root,'results',row.key);
        c=rec.setup; n=c.n; m=c.m;
        g=row.layout+1;
        t=row.variable;
        bounds=c.aperture*[n/4,1];
        assert(max(abs(t)-bounds,[],'all')<1e-8);
        for j=2:n
            assert(min(vecnorm(t(1:j-1,:)-t(j,:),2,2))>=.5-1e-8);
        end
        u=reshape(geo.folded(g,1:m,:),[m,2]);
        b=geo.gain(g,1:m);
        calc=@(v) objective(v,u,b,c.kappa,c.power,row.mode);
        e1=abs(calc(t)-row.objective);
        delta=zeros(size(t));
        for z=1:numel(t)
            d=zeros(size(t));d(z)=1e-5;
            delta(z)=(calc(t-2*d)-calc(t+2*d)+8*(calc(t+d)-calc(t-d)))/(12e-5);
        end
        R=activeNormals(t,bounds);
        if isempty(R)
            e2=norm(delta(:),inf);
        else
            e2=norm(delta(:)+R*lsqnonneg(R,-delta(:)),inf);
        end
        assert(strcmp(row.mode,'MRT'));
        H=channels(geo,waves,t,m,g,c.kappa);
        sample=zeros(10,1);
        for j=1:10
            h=H(:,:,j);
            r=h'*(sqrt(c.power)*h/norm(h,'fro'));
            sig=abs(diag(r)).^2;
            r(1:m+1:end)=0;
            sample(j)=sum(log2(1+sig./(1+sum(abs(r).^2,2))));
        end
        e3=abs(mean(sample)-row.rate);
        error2=max(error2,[e1,e2,e3]);
        adjustments=adjustments+1;
    end
end
assert(all(error2<[1e-7,1.1e-4,1e-7]));
gridError=0; gridScores=0; gridDistance=inf;
for n=[4,6]
    m=n-1;
    design=packet(root,'grid',['n' num2str(n)]);
    for label={'MRT','ZF'}
        mode=label{1};
        a=design.(mode);
        for i=1:numel(a.rows)
            v=a.rows(i);
            D=v.D;
            xs=linspace(-1.6,1.6,D);
            ys=linspace(-1.6,1.6+.8*(n==6),D);
            for g=1:50
                count=v.index(g,:);
                x=xs(1+floor(count/D));
                y=ys(1+mod(count,D));
                t=[x(:),y(:)];
                for pos=2:n
                    dist=vecnorm(t(1:pos-1,:)-t(pos,:),2,2);
                    gridDistance=min(gridDistance,min(dist));
                end
                h=channels(geo,waves,t,m,g,100);
                values=zeros(10,1);
                for j=1:10
                    G=h(:,:,j);
                    if strcmp(mode,'MRT')
                        W=G/norm(G,'fro');
                    else
                        V=pinv(G)';
                        W=V./vecnorm(V)/sqrt(m);
                    end
                    Y=G'*W;
                    desired=abs(diag(Y)).^2;
                    Y(1:m+1:end)=0;
                    values(j)=sum(log2(1+desired./(1+sum(abs(Y).^2,2))));
                end
                gridScores=gridScores+10;
                gridError=max(gridError,abs(mean(values)-v.mean(g)));
            end
        end
    end
end
assert(gridDistance>=.5-1e-9 && gridScores==26000 && gridError<1e-7);
report=struct('full_beam_error',beamError,'peak_excess',powerViolation,...
              'physical_samples',beamCount,'criterion_error',movementError,...
              'derivatives',gradientChecks,'kkt_maximum',gradientWorst,...
              'adjustments',adjustments,'adjustment_errors',error2,...
              'grid_scores',gridScores,'grid_error',gridError,'minimum_grid_spacing',gridDistance);
end

function G=channels(geo,waves,t,m,g,K)
n=size(t,1);
u=reshape(geo.folded(g,1:m,:),[m,2]);
a=exp(2i*pi*t*u.').*sqrt(K*geo.gain(g,1:m));
G=(a+permute(waves(g,:,1:n,1:m),[3 4 2 1]))/sqrt(1+K);
end

function f=objective(t,u,b,K,p,name)
n=size(t,1); m=size(u,1);
h=exp(2i*pi*t*u.');
if strcmp(name,'MRT')
    q=n*(2*K+1)/(K+1)^2;
    signal=(b.^2)*(n^2+q);
    cross=q+(K/(1+K))^2*abs(h'*h).^2;
    cross(1:m+1:end)=0;
    denom=n*sum(b)/p + b.*(b*cross);
    f=sum(log2(1+signal./denom));
else
    A=(eye(m)+K/n*(h'*h))/(1+K);
    [V,R]=qr(A);
    b2=real(diag(R\V'))';
    f=sum(log2(1+p*(n-m)*b./(m*b2)));
end
end

function R=activeNormals(t,bounds)
n=size(t,1);
R=zeros(numel(t),0);
for j=1:2
    for i=1:n
        if bounds(j)-abs(t(i,j))<=1e-7
            d=zeros(size(t)); d(i,j)=-sign(t(i,j));
            R=[R,d(:)]; %#ok<AGROW>
        end
    end
end
for i=2:n
    for j=1:i-1
        if norm(t(i,:)-t(j,:))^2-.25<=1e-7
            d=zeros(size(t)); d(i,:)=2*(t(i,:)-t(j,:)); d(j,:)=-d(i,:);
            R=[R,d(:)]; %#ok<AGROW>
        end
    end
end
end

function x=packet(root,folder,name)
x=jsondecode(fileread(fullfile(root,folder,[name '.json'])));
end
