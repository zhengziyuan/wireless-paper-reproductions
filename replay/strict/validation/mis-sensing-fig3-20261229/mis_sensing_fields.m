function [report,maps]=mis_sensing_fields(selectionFile,referenceDir)
% Independently evaluate three saved states, including the two selectors.
% Optional second argument provides little-endian double grids for validation.
% maps.x851 and maps.x3072 are [target, elevation, azimuth, field].
% Field 1 is gain normalized per placement. Field 2 is linear echo SINR.
if nargin<1,selectionFile=fullfile(fileparts(mfilename('fullpath')),'selections.json');end
if nargin<2,referenceDir='';end
data=jsondecode(fileread(selectionFile));
s=data.settings;
assert(s.reference_echo_db==-73.88 && strcmp(s.reference_echo_unit,'inverse_watt'));
assert(strcmp(s.reference_echo_noise_domain,'raw_per_PRI') && s.effective_reference_gain_factor==1);
assert(all(s.incidence_direction_cosines==0) && s.spacing_over_wavelength==1/3 && s.power_dbm==30);
assert(s.number_of_starts==6000 && s.outer_iterations==30 && s.rcg_max_iterations==4000);
beta2=10^(s.reference_echo_db/10);noise=10^((30-s.power_dbm)/10);
maps=struct();report=struct('runtime',version,'paper_pass',false,'compared',0);
[cc,rr]=ndgrid(0:19,0:19);r=rr(:);c=cc(:);
az=repmat([0;45;90],3,1);el=repelem([30;50;70],3);
k0=2*pi*s.spacing_over_wavelength;
A=exp(1i*k0*((sind(el).*cosd(az))*r.'+(sind(el).*sind(az))*c.'));
for id=[851,3072,5455]
    key=sprintf('x%d',id);z=data.states.(key);
    assert(z.original_start==id && numel(z.history)==30 && z.combined==(id~=3072));
    phi=complex(z.state.phi.real(:),z.state.phi.imag(:));
    theta=complex(z.state.theta.real(:),z.state.theta.imag(:));
    X=z.state.X;eta=z.state.eta;lambda=z.metrics.multipliers(:);
    assert(max(abs(abs([phi;theta])-1))<=32*eps && max(abs(sum(X,2)-1))<=32*eps && min(X(:))>=-32*eps);
    [~,sel]=max(X,[],2);one=eye(25);
    assert(isequal(one(sel,:),z.metrics.binary_schedule));
    T=ones(400,25);N=zeros(256,25);
    for u=1:25
        row=floor((u-1)/5);col=mod(u-1,5);
        indices=find(r>=row & r<row+16 & c>=col & c<col+16);
        T(indices,u)=theta;N(:,u)=indices;
    end
    panels=T.*phi;field=A*panels;echo=beta2*abs(field).^4;
    den=zeros(9,25);
    for k=1:9
        den(k,:)=noise+sum(echo([1:k-1,k+1:9],:),1);
    end
    gamma=echo./den;loc=sub2ind([9,25],(1:9)',sel);
    binary=gamma(loc);res=eta-sum(X.*gamma,2);
    assert(abs(min(binary)-z.metrics.min_binary_metric)<1e-9);
    assert(abs(max(res)-z.metrics.maximum_constraint)<1e-9);
    % Adjoint of the quotient, then project the complex aperture gradient.
    d=zeros(9,25);w=-lambda.*X;
    for k=1:9
        other=[1:k-1,k+1:9];
        d(k,:)=w(k,:)./den(k,:)-sum(w(other,:).*gamma(other,:)./den(other,:),1);
    end
    V=A'*(4*beta2*field.*abs(field).^2.*d);
    gp=sum(conj(T).*V,2);gt=zeros(256,1);
    for u=1:25
        gt=gt+conj(phi(N(:,u))).*V(N(:,u),u);
    end
    J=X+lambda.*gamma;
    for k=1:9
        mu=max((cumsum(sort(J(k,:),'descend'))-1)./(1:25));
        J(k,:)=X(k,:)-max(0,J(k,:)-mu);
    end
    grad=norm([gp-real(gp.*conj(phi)).*phi;gt-real(gt.*conj(theta)).*theta;J(:);sum(lambda)-1]);
    cp=max(abs(lambda.*res));
    assert(grad<z.history(end).tolerance && cp<=1e-6 && min(lambda)>=-1e-6 && max(res)<=1e-6);
    cap=find(strcmp({z.history.reason},'iteration_cap'));
    miss=find([z.history.norm]>[z.history.tolerance]);
    assert(isequal(isempty(miss),z.all_inner));
    assert((id==851 && isempty(cap)) || (id~=851 && isequal(cap,1) && z.history(1).stored_entries==4000));
    info=struct('source_id',id,'stationarity',grad,'complementarity',cp,'min_binary',min(binary), ...
        'maximum_constraint',max(res),'placements',sel,'inner_misses',numel(miss),'caps',numel(cap));
    if id~=5455
        raw=zeros(9,91,361);
        for j=1:361
            azj=j-181;
            B=exp((1i*k0*sind((0:90)'))*(r.'*cosd(azj)+c.'*sind(azj)));
            raw(:,:,j)=abs(B*panels(:,sel)).'.^2;
        end
        gain=raw./max(max(raw,[],3),[],2);sinr=beta2*raw.^2./den(loc);
        assert(all(isfinite(gain(:))) && all(isfinite(sinr(:))));
        onGrid=sinr(sub2ind(size(raw),(1:9)',el+1,az+181));
        assert(max(abs(onGrid-binary))<1e-9);
        maps.(key)=cat(4,gain,sinr);
        if ~isempty(referenceDir)
            path=fullfile(referenceDir,sprintf('grid-%d.bin',id));
            fid=fopen(path,'rb','ieee-le');assert(fid>=0);
            ref=fread(fid,numel(maps.(key))+1,'*double');fclose(fid);
            assert(numel(ref)==numel(maps.(key)));
            dif=abs(reshape(ref,size(maps.(key)))-maps.(key));
            info.max_gain_difference=max(dif(:,:,:,1),[],'all');
            info.max_sinr_difference=max(dif(:,:,:,2),[],'all');
            assert(max(dif(:)./(1+abs(ref)))<1e-10);
            report.compared=report.compared+numel(ref);
        end
    end
    report.(key)=info;
end
end
