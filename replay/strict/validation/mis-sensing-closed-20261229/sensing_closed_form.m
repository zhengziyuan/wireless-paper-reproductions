function result=sensing_closed_form()
% All distinct geometries in the published sweeps. The lower-level routines
% are the original MATLAB field, SINR, smooth PSLR and closed-form functions.
root=fileparts(mfilename('fullpath'));
s=jsondecode(fileread(fullfile(root,'settings.json')));
cfg=s.physics;points=s.points;
assert(numel(points)==92 && cfg.reference_echo_db==-73.88 && cfg.power_dbm==30);
assert(isequal(cfg.pslr_grid(:),[60;60]) && cfg.effective_reference_gain_factor==1);
assert(strcmp(cfg.reference_echo_noise_domain,'raw_per_PRI') && strcmp(cfg.reference_echo_unit,'inverse_watt'));
rows=cell(numel(points),1);
for i=1:numel(points)
  q=make_model(points(i),cfg,false);
  sol=evaluate_closed(q);
  if ~sol.available
     assert(q.U==1 && contains(sol.reason,'singular'));
     rows{i}=struct('status','undefined','index',i-1);
     continue
  end
  z=as_state(sol.state);
  [~,~,~,power]=fields(q,z);
  score=metric(q,z,"sinr");
  which=sol.selected_positions(:);
  sel=sub2ind(size(score),(1:q.targets)',which+1);
  values=score(sel);
  assert(min(values)==sol.minimum_sinr && nnz(z.X)==q.targets && all(z.X(sel)==1));
  rows{i}=struct('index',i-1,'status','defined','choices',which,'target',values, ...
      'minimum',min(values),'all_sinr',score,'fields',power,'phase_error',max(abs(abs([z.phi;z.theta])-1)));
end
q=make_model(points(1),cfg,true);
sol=evaluate_closed(q);
z=as_state(sol.state);
[~,~,~,power]=fields(q,z);
assert(isequal(size(power),[3609,25]));
echo=q.beta.*power.^2;
mask=q.config.pslr_opponents;
x=(1:q.targets)';
sel=sol.selected_positions(:)+1;
sidx=sub2ind([q.targets,q.U],x,sel);
idx=sub2ind([q.K,q.U],x,sel);
peak=zeros(size(x));counts=peak;
for t=1:q.targets
    peak(t)=max(echo(mask{t}+1,sel(t)));
    counts(t)=numel(mask{t});
end
a=metric(q,z,"pslr");
q.config.pslr_mu=cfg.pslr_mu_terminal;
b=metric(q,z,"pslr");
guard=struct('exact',echo(idx)./peak,'peak',peak,'counts',counts,'initial',a(sidx),'final',b(sidx));
result=struct('matlab',{rows},'mask',guard);
end

function z=as_state(s)
z=struct('phi',complex(s.phi.real(:),s.phi.imag(:)), ...
         'theta',complex(s.theta.real(:),s.theta.imag(:)),'X',s.X,'eta',s.eta);
end

function cells=as_cells(x)
if iscell(x),cells=x;elseif isempty(x),cells={};else,cells=arrayfun(@(y)y,x,'UniformOutput',false);end
end

function model=build_model(cfg)
mr=cfg.ms1(1);mc=cfg.ms1(2);nr=cfg.ms2(1);nc=cfg.ms2(2);
model.M=mr*mc;model.N=nr*nc;model.config=cfg;
if nr==0||nc==0,ix=zeros(1,0);else
assert(nr<=mr&&nc<=mc);ix=zeros((mr-nr+1)*(mc-nc+1),nr*nc);u=0;
for r=0:mr-nr,for c=0:mc-nc,u=u+1;n=0;for i=0:nr-1,for j=0:nc-1,n=n+1;ix(u,n)=(r+i)*mc+c+j+1;end,end,end,end
end
model.indices=ix;model.U=size(ix,1);coords=zeros(model.M,2);m=0;
for r=0:mr-1,for c=0:mc-1,m=m+1;coords(m,:)=[r c];end,end
az=deg2rad(cfg.azimuth_deg(:));el=deg2rad(cfg.elevation_deg(:));
direction=[sin(el).*cos(az),sin(el).*sin(az)];
model.c=exp(2i*pi*cfg.spacing_over_wavelength*(direction*coords.'));
model.c=model.c.*exp(2i*pi*cfg.spacing_over_wavelength*(coords*cfg.incidence_direction_cosines(:))).';
model.K=numel(az);if isfield(cfg,'number_of_targets'),model.targets=cfg.number_of_targets;else,model.targets=model.K;end
if isfield(cfg,'echo_beta_squared'),b=cfg.echo_beta_squared;else,b=1;end
if isscalar(b),model.beta=repmat(b,model.K,1);else,model.beta=b(:);end
end

function [bar,v,q,a]=fields(model,z)
bar=ones(model.U,model.M);
for u=1:model.U,bar(u,model.indices(u,:))=z.theta.';end
v=bar.*z.phi.';q=model.c*v.';a=abs(q).^2;
end

function bundle=forward_bundle(model,z)
[bar,~,q,a]=fields(model,z);bundle=struct('bar',bar,'q',q,'a',a);
end

function result=self_excluded_sum(values,targets)
% Same complete sum: never subtract a much larger wanted echo from the total.
result=zeros(targets,size(values,2));
for k=1:targets,others=[1:k-1,k+1:size(values,1)];result(k,:)=sum(values(others,:),1);end
end

function [gamma,gp,gt]=metric(model,z,objective,W,prepared)
if nargin<5,prepared=forward_bundle(model,z);end
bar=prepared.bar;q=prepared.q;a=prepared.a;targets=model.targets;doGradient=nargin>=4&&~isempty(W);
if objective=="communications"
gamma=model.config.reference_snr*a;
elseif objective=="sinr"
S=model.beta.*a.^2;D=self_excluded_sum(S,targets)+model.config.noise_over_power;gamma=S(1:targets,:)./D;
if doGradient
weighted=W.*S(1:targets,:)./D.^2;coeff=zeros(size(S));
for k=1:model.K
if k<=targets,others=[1:k-1,k+1:targets];coeff(k,:)=W(k,:)./D(k,:)-sum(weighted(others,:),1);
else,coeff(k,:)=-sum(weighted,1);end
end
end
elseif objective=="pslr"
S=model.beta.*a.^2;mu=model.config.pslr_mu;e=model.config.pslr_epsilon;gamma=zeros(targets,model.U);coeff=zeros(size(S));
opponents=as_cells(model.config.pslr_opponents);
for k=1:targets
idx=opponents{k}(:)+1;ratios=S(k,:)./(S(idx,:)+e);mn=min(ratios,[],1);ex=exp(-(ratios-mn)/mu);pi=ex./sum(ex,1);gamma(k,:)=mn-mu*log(sum(ex,1));
if doGradient,wpi=W(k,:).*pi;coeff(k,:)=coeff(k,:)+sum(wpi./(S(idx,:)+e),1);coeff(idx,:)=coeff(idx,:)-wpi.*S(k,:)./(S(idx,:)+e).^2;end
end
else,error('Unknown objective');end
if ~doGradient,gp=[];gt=[];return;end
if objective=="communications",aq=2*model.config.reference_snr*W.*q;else,aq=4*coeff.*model.beta.*a.*q;end
gv=model.c'*aq;gp=sum(conj(bar.').*gv,2);gt=zeros(model.N,1);
for u=1:model.U,idx=model.indices(u,:);gt=gt+conj(z.phi(idx)).*gv(idx,u);end
end

function state=serialize(z)
state=struct();names=fieldnames(z);for n=1:numel(names),b=names{n};v=z.(b);if strcmp(b,'phi')||strcmp(b,'theta'),state.(b)=struct('real',real(v),'imag',imag(v));else,state.(b)=v;end,end
end

function model=make_model(point,settings,pslr)
if string(settings.kind)=="communications"
K=point.K;if K==1,az=0;else,az=linspace(-60,60,K);end,el=45*ones(1,K);
else
% Original EPS axes/markers recover phi0/45/90, theta30/50/70.
% Eq3c defines phi=azimuth, theta=elevation; numerical text swaps ranges.
kp=point.Kphi;kt=point.Ktheta;if kp==1,azimuth=45;else,azimuth=linspace(0,90,kp);end
if kt==1,elevation=50;else,elevation=linspace(30,70,kt);end
az=repmat(azimuth,1,kt);el=repelem(elevation,kp);K=numel(az);
end
cfg=struct('ms1',point.ms1,'ms2',point.ms2,'azimuth_deg',az,'elevation_deg',el,'spacing_over_wavelength',settings.spacing_over_wavelength,'incidence_direction_cosines',settings.incidence_direction_cosines,'number_of_targets',K,'reference_snr',.01);
if string(settings.kind)=="communications",cfg.reference_snr=settings.reference_snr;else
P=settings.power_dbm;if isfield(point,'power_dbm'),P=point.power_dbm;end
contract=normalization_contract(settings,P);cfg.normalization_contract=contract;
cfg.echo_beta_squared=contract.echo_beta_squared;cfg.noise_over_power=contract.noise_over_power;
end
if pslr
gp=settings.pslr_grid(1);gt=settings.pslr_grid(2);caz=repmat(linspace(0,90,gp),1,gt);cel=repelem(linspace(30,70,gt),gp);
cfg.azimuth_deg=[az,caz];cfg.elevation_deg=[el,cel];cfg.echo_beta_squared=[repmat(contract.echo_beta_squared,1,K),repmat(contract.echo_beta_squared*settings.clutter_relative_echo,1,gp*gt)];
cfg.pslr_opponents=cell(K,1);
for k=1:K,outside=abs(caz-az(k))>settings.mainlobe_guard_azimuth_deg|abs(cel-el(k))>settings.mainlobe_guard_elevation_deg;cfg.pslr_opponents{k}=[setdiff(0:K-1,k-1),K+find(outside)-1];end
cfg.pslr_mu=settings.pslr_mu_initial;cfg.pslr_epsilon=settings.pslr_epsilon;
end
model=build_model(cfg);
end

function out=evaluate_closed(model)
mr=model.config.ms1(1);mc=model.config.ms1(2);nr=model.config.ms2(1);nc=model.config.ms2(2);ur=mr-nr+1;uc=mc-nc+1;
if min(ur,uc)<=1,out=struct('available',false,'reason','Published closed-form A is singular when Ur or Uc equals one');return;end
d=model.config.spacing_over_wavelength;A=pi/d*max(1/(ur-1),1/(uc-1));phase=zeros(model.M,1);nphase=zeros(model.N,1);m=0;
% Eq61 has negative array exponent. Our fields use positive exponent, so
% conjugate both same-reference chirps; do not offset only the MS2 origin.
for r=0:mr-1,for c=0:mc-1,m=m+1;phase(m)=-A*d*d*(r*r+c*c);end,end
n=0;for r=0:nr-1,for c=0:nc-1,n=n+1;nphase(n)=A*d*d*(r*r+c*c);end,end
z=struct('phi',exp(1i*phase),'theta',exp(1i*nphase),'X',zeros(model.targets,model.U),'eta',0);gm=metric(model,z,"sinr");
az=deg2rad(model.config.azimuth_deg(1:model.targets));el=deg2rad(model.config.elevation_deg(1:model.targets));rows=min(ur-1,max(0,floor(pi/(A*d)*sin(el).*cos(az)+.5)));cols=min(uc-1,max(0,floor(pi/(A*d)*sin(el).*sin(az)+.5)));selected=rows(:)*uc+cols(:)+1;values=zeros(model.targets,1);
for k=1:model.targets,z.X(k,selected(k))=1;values(k)=gm(k,selected(k));end
out=struct('available',true,'minimum_sinr',min(values),'selected_positions',selected-1,'state',serialize(z),'closed_form_convention','same_reference_conjugated_chirps_for_positive_array_exponent','scheduling_rule','source_positive_displacement_law_nearest_admissible_index_not_SINR_search','coordinate_origin','both_layers_zero_based_shared_reference_no_MS2_only_offset','original_figure_reproduction_certified',false);
end

function contract = normalization_contract(settings, powerDbm)
% Explicit SI reference and matched-noise contract; no implicit PRI count.
if nargin<2,powerDbm=settings.power_dbm;end
required={'reference_echo_db','reference_echo_unit','reference_echo_noise_domain','effective_reference_gain_factor'};
for k=1:numel(required),assert(isfield(settings,required{k}),['Explicit sensing normalization field required: ',required{k}]);end
unit=string(settings.reference_echo_unit);domain=string(settings.reference_echo_noise_domain);
assert(any(unit==["inverse_watt","inverse_milliwatt"]),'Invalid reference_echo_unit');
assert(any(domain==["raw_per_PRI","processed"]),'Invalid reference_echo_noise_domain');
gain=settings.effective_reference_gain_factor;
assert(isscalar(gain)&&isfinite(gain)&&gain>0,'Effective reference gain must be finite and positive');
assert(domain~="processed"||gain==1,'Processed reference already includes gain; double counting rejected');
referenceDb=settings.reference_echo_db;
assert(isscalar(referenceDb)&&isfinite(referenceDb)&&isscalar(powerDbm)&&isfinite(powerDbm),'Reference level and power must be finite scalars');
siDb=referenceDb+30*double(unit=="inverse_milliwatt");
ratio=10^(siDb/10);powerWatt=10^((powerDbm-30)/10);
assert(isfinite(ratio)&&ratio>0&&isfinite(powerWatt)&&powerWatt>0,'SI ratio and power must remain finite and positive');
effectiveRatio=ratio*gain;effectivePower=powerWatt*gain;
assert(isfinite(effectiveRatio)&&effectiveRatio>0&&isfinite(effectivePower)&&effectivePower>0,'Effective products must remain finite and positive');
noiseOverPower=1/effectivePower;assert(isfinite(noiseOverPower)&&noiseOverPower>0,'Effective noise must remain finite and positive');
if isfield(settings,'normalization_status'),status=settings.normalization_status;else,status='explicit_contract_not_source_parameter_certification';end
contract=struct('physical_power_dbm',powerDbm,'physical_power_watt',powerWatt,...
    'input_reference_echo_db',referenceDb,'input_reference_echo_unit',char(unit),...
    'reference_echo_db_per_watt',siDb,'reference_echo_ratio_per_watt',ratio,...
    'reference_echo_noise_domain',char(domain),'effective_reference_gain_factor',gain,...
    'effective_reference_ratio_per_watt',effectiveRatio,'echo_beta_squared',ratio,...
    'noise_over_power',noiseOverPower,'normalization_status',status,...
    'physical_processing_origin_verified',false);
end
