function report=check_local(folder)
%CHECK_LOCAL Independently reconstruct the weighted fixed-rival envelope.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
entries=jsondecode(fileread(fullfile(folder,'stationarity.json')));
checks=jsondecode(fileread(fullfile(folder,'enclosures.json')));
t=readtable(fullfile(folder,'local-gain.csv'),'TextType','string');
eta=10^(-7.388);tiny=1e-12;scale=10/log(10);
[c,r]=ndgrid(0:19,0:19);
[d,b]=ndgrid(0:15,0:15);
[az,pol]=ndgrid([0 45 90],[30 50 70]);
az=az(:);pol=pol(:);
names=fieldnames(entries);
assert(numel(names)==2 && height(t)==16)
maxError=0;count=0;
for j=1:numel(names)
    name=names{j};ref=entries.(name);test=checks.(name);
    q=jsondecode(fileread(fullfile(folder,test.filename)));
    p=complex(q.phi(:,1),q.phi(:,2));u=complex(q.theta(:,1),q.theta(:,2));
    weights=[q.test.active.weight]';weights=weights/sum(weights);
    floors=q.test.floor;
    vals=t(strcmp(t.design,name),:);radius=vals.radius(:)';
    assert(isequal(size(radius),[1 8]) && all(radius>0))
    V=sqrt(656);
    H=zeros(656);g=zeros(1,656);z=0;
    U2=zeros(size(radius));U3=U2;low=inf(size(radius));
    for k=1:9
        pos=q.point.slots(k);
        ix=1+20*(b(:)+floor(pos/5))+d(:)+mod(pos,5);
        M=sparse([1:400 ix'],1:656,ones(1,656),400,656);
        w=p;w(ix)=w(ix).*u;
        ids=find([q.test.active.target]==k-1);
        rays=[az(k) pol(k);reshape([q.test.active(ids).angles],2,[])'];
        B=exp(2i*pi/3*sind(rays(:,2)).*(cosd(rays(:,1))*r(:)'+sind(rays(:,1))*c(:)'));
        field=B.*w.';y=sum(field,2);power=eta*abs(y).^4;
        a=weights(ids);a=a(:);
        beta=floors.multipliers(k);mu=sum(a)+beta;
        z=z+mu*log(power(1))-beta*log(floors.minimum(k))-a'*log(power(2:end)+tiny);
        frac=power(2:end)./(power(2:end)+tiny);
        co=[mu;-a.*frac];
        R=field./y;Y=R*M;
        J=-4*imag(Y);
        g=g+co'*J;
        H=H+4*real(Y.'*(co.*Y))-4*full(M'*spdiags(real(R)'*co,0,400,400)*M);
        H=H-J(2:end,:)'*((a.*frac.*(1-frac)).*J(2:end,:));
        margin=abs(y)-V*radius-1e-9;
        assert(min(margin(:))>0)
        low=min(low,min(margin,[],1));
        one=4*V./margin;
        two=8./margin+4*V^2./margin.^2;
        three=8*sqrt(2)./margin+24*V./margin.^2+8*V^3./margin.^3;
        extra=min(.25,tiny./(eta*margin.^4+tiny)).*(3*one.*two+one.^3);
        U2=U2+[mu;a]'*two;
        U3=U3+[mu;a]'*three+a'*extra(2:end,:);
    end
    e=max(eig((H+H')/2));
    [~,flag]=chol(ref.fixed_upper*eye(656)-(H+H')/2);
    assert(flag==0)
    err=[e-ref.fixed_eigenvalue,norm(g)-ref.gradient,z-test.lower_db/scale-ref.slack];
    front=max(0,z-test.lower_db/scale)+norm(g)*radius+1e-9;
    simple=scale*(front+U2.*radius.^2/2);
    cubic=scale*(front+ref.fixed_upper*radius.^2/2+U3.*radius.^3/6);
    limit=min(simple,cubic);
    err=[err,low-vals.guaranteed_voltage',U2-vals.second_derivative',U3-vals.third_derivative',...
         simple-vals.quadratic_bound_db',cubic-vals.cubic_bound_db',limit-vals.maximum_gain_db',...
         limit+test.lower_db-vals.absolute_upper_db',radius/V*180/pi-vals.rms_degrees'];
    maxError=max(maxError,max(abs(err)));
    count=count+numel(radius);
end
assert(maxError<1e-7)
report=struct('designs',numel(names),'radii',count,'maximumError',maxError);
end
