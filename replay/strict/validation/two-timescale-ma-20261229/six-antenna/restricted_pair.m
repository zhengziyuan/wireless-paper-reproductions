function out=restricted_pair(job,config,carried)
% Mobile branches of the original experiment. Call with the full job and
% configuration after adding strict/two-timescale-ma to the MATLAB path.
% Local functions from run_strict_two_timescale_ma_full_v2.m are unchanged.
% The optional bit mask reserves MRT (1) and ZF (2) for separately
% certified full trajectories from a wider region in the same language.
if nargin<3,carried=0;end
assert(ismember(carried,0:3));
assert(job.figure==20 && job.N==6 && job.M==5 && job.kappa==100 && job.power==1);
assert(config.maximum_AO_iterations==10000 && config.fractional_increase_threshold==5e-5);
assert(strcmp(config.matlab_convex_solver,'certified_exact_2d'));
assert(~any(isfield(job,{'estimated_geometry','initial_positions','antenna_position_error'})));
[c,initial]=ma_scenario(config,job.N,job.M,job.kappa,job.power,job.A,job.geometry);
c.region_lower=job.region_lower(:);c.region_upper=job.region_upper(:);
assert(isequal(c.region_lower,[-1.6;-1.6]) && isequal(c.region_upper,[1.6;2.4]));
nlos=complex(job.nlos_re,job.nlos_im);
assert(isequal([size(nlos,1),size(nlos,2),size(nlos,3)],[1000,job.N,job.M]) && config.nlos_realizations_per_geometry==1000);
out=struct('carried',carried);
for label={'MRT','ZF'}
    mode=label{1};
    if bitand(carried,1+strcmp(mode,'ZF')),continue;end
    [pos,h]=ma_optimize(initial,c,mode);
    rates=ma_instantaneous(pos,c,nlos,mode,false);
    assert(numel(rates.sample_sum_rates)==1000 && all(isfinite(rates.sample_sum_rates)));
    d=h.coordinate_updates;
    assert(numel(d)==(numel(h.objective)-1)*job.N);
    cert=[d.certificate];
    ok=strcmp({d.solver_status},'certified_global_2d') & [d.original_subproblem_unchanged] & ...
       [cert.global_objective_gap_upper_bound]<=[cert.global_objective_gap_tolerance] & ...
       [cert.maximum_normalized_constraint_violation]<=[cert.normalized_constraint_tolerance];
    assert(all([d.sweep]==floor((0:numel(d)-1)/job.N)) && all([d.antenna]==mod(0:numel(d)-1,job.N)));
    out.(mode)=struct('objective',h.objective,'positions',h.positions,'converged',h.converged, ...
        'termination',h.termination,'coordinates',numel(d),'certificate_misses',sum(~ok), ...
        'samples',rates.sample_sum_rates,'mean',rates.mean_sum_rate, ...
        'max_power_error',max(abs(rates.powers-c.power)),'max_leakage',max(rates.off_diagonal_amplitude));
end
end

function [c,t]=ma_scenario(config,N,M,kappa,power,A,geometry)
c=config;field=matlab.lang.makeValidName(num2str(N));if ~isfield(config.antenna_factorization,field),error('Explicit factorization needed.');end
factor=config.antenna_factorization.(field);nr=factor(1);nc=factor(2);
c.wavelength=1;c.minimum_distance=0.5;c.power=power;c.noise=ones(M,1)*1e-11;c.region_lower=[-nr*A/2;-nc*A/2];c.region_upper=-c.region_lower;c.rician=ones(M,1)*kappa;
theta=geometry.elevation(:);phi=geometry.azimuth(:);c.directions=[cos(theta).*sin(phi),sin(theta)];c.beta=1e-4*geometry.distances_m(:).^(-2.8);
x=((0:nr-1)-(nr-1)/2)/2;y=((0:nc-1)-(nc-1)/2)/2;t=zeros(N,2);index=1;
for a=x,for b=y,t(index,:)=[a,b];index=index+1;end,end
end

function H=ma_los(t,c)
H=exp(2i*pi/c.wavelength*(t*c.directions'));
end

function [value,gradient,curvature,rates]=ma_mrt(t,c,antenna)
if nargin<3,antenna=[];end
N=size(t,1);M=numel(c.beta);beta=c.beta(:);kap=c.rician(:);directions=c.directions;wave=2*pi/c.wavelength;
numerator=beta.^2.*(N^2+N*(2*kap+1)./(kap+1).^2);denominator=c.noise(:)*N*sum(beta)/c.power;
gd=zeros(M,N,2);psi=zeros(M,1);
for u=1:M
    bound=zeros(2);
    for v=1:M
        if v==u,continue;end
        d=directions(u,:)-directions(v,:);e=exp(1i*wave*(t*d'));z=sum(e);q=beta(u)*beta(v)*kap(u)*kap(v)/((kap(u)+1)*(kap(v)+1));
        denominator(u)=denominator(u)+q*abs(z)^2+beta(u)*beta(v)*N*(kap(u)+kap(v)+1)/((kap(u)+1)*(kap(v)+1));
        der=2*q*real(conj(z)*1i*wave*(e.*d));gd(u,:,:)=gd(u,:,:)+reshape(der,1,N,2);
        if ~isempty(antenna),bound=bound+q*abs(z-e(antenna))*abs(d'*d);end
    end
    if ~isempty(antenna)
        if strcmp(c.interpretations.mrt_curvature,'equation_29a_max_eigenvalue'),psi(u)=2*wave^2*max(eig(bound));
        elseif strcmp(c.interpretations.mrt_curvature,'equation_29b_as_printed')
            rad=(bound(1,1)-bound(2,2))^2-4*bound(1,2)^2;if rad<0,error('Printed Eq29b has negative radicand.');end
            psi(u)=wave^2*(trace(bound)+sqrt(rad));
        else,error('MRT curvature interpretation required.');end
    end
end
weight=numerator./(log(2)*denominator.*(denominator+numerator));rates=log2(1+numerator./denominator);value=sum(rates);
gradient=-reshape(sum(gd.*reshape(weight,M,1,1),1),N,2);curvature=weight'*psi;
end

function [value,rates,Sigma,eta]=ma_zf(t,c)
H=ma_los(t,c);[N,M]=size(H);if N<=M,error('ZF bound requires N>M.');end
kap=c.rician(:);scale=sqrt(kap./(kap+1));Sigma=diag(1./(kap+1))+(H'*H).*(scale*scale')/N;
inverse=Sigma\eye(M);eta=c.power*c.beta(:)*(N-M)./(M*c.noise(:));rates=log2(1+eta./real(diag(inverse)));value=sum(rates);
end

function s=ma_zf_surrogate(t,c,antenna)
H=ma_los(t,c);[N,M]=size(H);scale=diag(sqrt(c.rician(:)./(c.rician(:)+1)));g=conj(H(antenna,:)).';
Theta1=H'*H-g*g';Theta2=diag(1./(c.rician(:)+1))+scale*Theta1*scale/N;inverse=Theta2\eye(M);Y=N/M*eye(M)+scale*inverse*scale;
chi=zeros(M,1);f0=zeros(M,1);gradient=zeros(M,2);curvature=zeros(M,1);ratio=zeros(M,1);qrows=zeros(M,M);a=real(g'*Y*g);wave=2*pi/c.wavelength;
for u=1:M
    row=inverse*scale;ell=conj(row(u,:)).';X=real(inverse(u,u))*Y-ell*ell';b=real(g'*X*g);lmax=max(real(eig((X+X')/2)));
    q=2/b*(g'*(Y-a/b*(X-lmax*eye(M))));chi(u)=-a/b^2*(2*lmax*M-b);
    phase=wave*(c.directions*t(antenna,:)')-angle(q).';f0(u)=sum(abs(q).'.*cos(phase));gradient(u,:)=-wave*(abs(q).'.*sin(phase))'*c.directions;
    bound=zeros(2);for v=1:M,d=c.directions(v,:);bound=bound+abs(q(v))*abs(d'*d);end
    curvature(u)=wave^2*max(eig(bound));ratio(u)=a/b;qrows(u,:)=q;
end
s=struct('chi',chi,'f0',f0,'gradient',gradient,'curvature',curvature,'ratio',ratio,'q',qrows,'Y',Y);
end

function [trial,record]=ma_coordinate(t,c,antenna,mode)
if strcmp(c.matlab_convex_solver,'certified_exact_2d')
    if strcmp(mode,'MRT')
        [value,gradient,curvature]=ma_mrt(t,c,antenna);[delta,certificate]=ma_exact_coordinate(t,c,antenna,mode,gradient(antenna,:)',curvature,[],[],[],value);
    else
        if ~strcmp(c.interpretations.zf_spacing,'P5n_with_equation_30_spacing'),error('Explicit original ZF spacing required');end
        [value,~,~,eta]=ma_zf(t,c);s=ma_zf_surrogate(t,c,antenna);[delta,certificate]=ma_exact_coordinate(t,c,antenna,mode,[],[],s.ratio+1./eta,s.gradient,s.curvature,value);
    end
    trial=t;trial(antenna,:)=trial(antenna,:)+delta';if strcmp(mode,'MRT'),actual=ma_mrt(trial,c);else,actual=ma_zf(trial,c);end
    lower=value+certificate.minorant_increment;
    if actual<lower-c.verification_tolerance||actual<value-c.verification_tolerance,error('Exact2D source surrogate/update validation failed');end
    record=struct('before',value,'after',actual,'surrogate',lower,'lower_bound_gap',actual-lower,'solver_status','certified_global_2d',...
        'solver_iterations',[],'original_subproblem_unchanged',true,'certificate',certificate);return;
end
if strcmp(mode,'MRT'),[value,gradient,curvature]=ma_mrt(t,c,antenna);variableScale=sqrt(max(curvature,1));objectiveConstant=value;
else
    if ~strcmp(c.interpretations.zf_spacing,'P5n_with_equation_30_spacing'),error('ZF spacing interpretation required.');end
    [value,~,~,eta]=ma_zf(t,c);s=ma_zf_surrogate(t,c,antenna);base=s.ratio+1./eta;
    localCurvature=(sum(s.curvature./base)*eye(2)+s.gradient'*((1./base.^2).*s.gradient))/log(2);
    variableScale=sqrt(max(max(eig(localCurvature)),1));objectiveConstant=sum(log2(eta.*base));
end
cvx_solver(c.matlab_convex_solver);
cvx_begin quiet
    cvx_precision(c.matlab_cvx_precision)
    variable u(2)
    expression x(2)
    expression delta(2)
    delta=u/variableScale;x=t(antenna,:)'+delta;
    if strcmp(mode,'MRT')
        maximize(gradient(antenna,:)*delta-curvature/2*sum_square(delta))
    else
        % Exact tangency chi+f0=a/b and log identity; no new minorant.
        maximize(sum(log(1+(s.gradient*delta-s.curvature/2*sum_square(delta))./base))/log(2))
    end
    subject to
        x>=c.region_lower(:);x<=c.region_upper(:);
        for v=1:size(t,1)
            if v~=antenna,d=t(antenna,:)-t(v,:);2*d*delta+d*d'>=c.minimum_distance^2;end
        end
cvx_end
if ~strcmp(cvx_status,'Solved'),error('Original convex subproblem status %s; no substitute update.',cvx_status);end
trial=t;trial(antenna,:)=x';if strcmp(mode,'MRT'),actual=ma_mrt(trial,c);else,actual=ma_zf(trial,c);end
sourceSurrogate=cvx_optval+objectiveConstant;
if actual<sourceSurrogate-c.verification_tolerance || actual<value-c.verification_tolerance,error('Original surrogate/update validation failed.');end
record=struct('before',value,'after',actual,'surrogate',sourceSurrogate,'lower_bound_gap',actual-sourceSurrogate,...
    'canonicalization','bijective_curvature_scaled_centered_displacement_and_constant_objective_removal','variable_scale',variableScale,...
    'solver_status',cvx_status,'solver_iterations',[],'original_subproblem_unchanged',true);
end

function [t,hist]=ma_optimize(t,c,mode)
if strcmp(mode,'MRT'),value=ma_mrt(t,c);else,value=ma_zf(t,c);end
objective=value;positions=reshape(t,1,size(t,1),2);records=struct([]);converged=false;
for sweep=0:c.maximum_AO_iterations-1
    for antenna=1:size(t,1),[t,record]=ma_coordinate(t,c,antenna,mode);record.sweep=sweep;record.antenna=antenna-1;if isempty(records),records=record;else,records(end+1)=record;end;end %#ok<AGROW>
    if strcmp(mode,'MRT'),value=ma_mrt(t,c);else,value=ma_zf(t,c);end
    objective(end+1)=value; %#ok<AGROW>
    positions(end+1,:,:)=reshape(t,1,size(t,1),2); %#ok<AGROW>
    if (objective(end)-objective(end-1))/abs(objective(end-1))<c.fractional_increase_threshold,converged=true;break;end
end
termination='configured_iteration_cap';if converged,termination='fractional_increase';end
hist=struct('objective',objective,'positions',positions,'coordinate_updates',records,'converged',converged,'termination',termination);
end

function S=ma_covariance(t,c)
distance=sqrt(sum((reshape(t,size(t,1),1,2)-reshape(t,1,size(t,1),2)).^2,3));S=besselj(0,2*pi*distance/c.wavelength);
end

function value=ma_correlated_mrt(t,c)
H=ma_los(t,c);[N,M]=size(H);S=ma_covariance(t,c);beta=c.beta(:);kap=c.rician(:);q=real(sum(conj(H).*(S*H),1))';traceS=trace(S*S);
numerator=beta.^2.*(N^2+(2*kap.*q+traceS)./(kap+1).^2);denominator=c.noise(:)*N*sum(beta)/c.power;gram=abs(H'*H).^2;
for u=1:M,for v=1:M,if v~=u,denominator(u)=denominator(u)+beta(u)*beta(v)*(kap(u)*kap(v)*gram(u,v)+kap(u)*q(u)+kap(v)*q(v)+traceS)/((kap(u)+1)*(kap(v)+1));end,end,end
value=sum(log2(1+numerator./denominator));
end

function out=ma_instantaneous(t,c,nlos,mode,correlated)
if nargin<5,correlated=false;end
Hbar=ma_los(t,c);[N,M]=size(Hbar);sampleCount=size(nlos,1);rates=zeros(1,sampleCount);powers=rates;leakage=rates;
root=eye(N);if correlated,S=ma_covariance(t,c);[V,L]=eig((S+S')/2);lambda=real(diag(L));if min(lambda)<-c.verification_tolerance,error('Bessel covariance not PSD.');end;root=V*diag(sqrt(max(lambda,0)))*V';end
for index=1:sampleCount
    sample=root*reshape(nlos(index,:,:),N,M);H=Hbar.*sqrt(c.beta(:).*c.rician(:)./(c.rician(:)+1))'+sample.*sqrt(c.beta(:)./(c.rician(:)+1))';
    if strcmp(mode,'MRT'),W=H*sqrt(c.power/sum(abs(H(:)).^2));else,V=H/(H'*H);W=V./vecnorm(V,2,1)*sqrt(c.power/M);end
    gain=abs(H'*W).^2;signal=diag(gain);rates(index)=sum(log2(1+signal./(sum(gain,2)-signal+c.noise(:))));powers(index)=sum(abs(W(:)).^2);
    hw=H'*W;off=hw-diag(diag(hw));leakage(index)=max(abs(off(:)));
end
out=struct('sample_sum_rates',rates,'mean_sum_rate',mean(rates),'powers',powers,'off_diagonal_amplitude',leakage);
end
