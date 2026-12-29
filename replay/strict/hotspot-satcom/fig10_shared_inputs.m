function [scene,x,phases,P,target,info]=fig10_shared_inputs(f)
% Exact shared numerical inputs for the journal-default U=1..6 scenarios.
% The geometry is reconstructed. It is not an authenticated author cache.
here=fileparts(mfilename('fullpath'));
cfg=jsondecode(fileread(fullfile(here,'statistical_final_ieee_defaults_config.json')));
U=f.U;K=16-U;db=f.satellite_db;
assert(ismember(U,1:6)&&ismember(db,[0,10,20]));
[scene,target]=strict_hotspot_ieee_case_settings(cfg,U,db);
assert(isequal([f.U,f.K,f.N,f.J,f.M,f.satellite_db,f.ground_db,f.nhu_db, ...
    f.total_power_w,f.noise,f.monte_carlo,f.scenario_seed],[U,K,16,16,25,db,0,3,100,1,1000,3309957]));
assert(~f.author_coordinates_recovered);
rng(f.scenario_seed,'twister');
native=strict_hotspot_geometry(scene);
names=fieldnames(native.mean_inputs);x=struct();maximum=0;
assert(isequal(sort(names),sort(fieldnames(f.mean_inputs))));
for k=1:numel(names)
    key=names{k};a=native.mean_inputs.(key);b=f.mean_inputs.(key);
    if isstruct(b),b=complex(b.real,b.imag);end
    if isrow(a),b=b(:).';end
    assert(isequal(size(a),size(b)) && all(isfinite(b(:))),'Invalid moment dimensions');
    gap=max(abs(a(:)-b(:)));
    assert(all(abs(a(:)-b(:))<=2e-12+5e-10*abs(a(:))),'Native geometry differs in %s',key);
    maximum=max(gap,maximum);x.(key)=b;
end
p=complex(f.phases.real,f.phases.imag);
assert(isequal(size(p),[U+1,25]) && max(abs(abs(p(:)).^2-1))<=1e-12);
phases=strict_hotspot_ensemble('phases',p(1,:),f.scenario_seed,U);
phaseDelta=0;
for j=1:U+1
    phaseDelta=max(phaseDelta,norm(p(j,:).'-phases{j},inf));
    phases{j}=p(j,:);
end
assert(phaseDelta<=1e-14);
P=complex(f.projector_square.real,f.projector_square.imag);
assert(isequal(size(P),[16,16]) && norm(P-P','fro')<=2e-12 && min(eig(P))>=-2e-12);
info=struct('moment_max_abs',maximum,'phase_schedule_max_abs',phaseDelta, ...
    'initial_phase_source','explicit_shared_array','native_geometry_checked',true, ...
    'historical_author_inputs_verified',false);
end
