function result=fig10_native_start(f,scheme,sid,checkpoint,resume)
% Solve one complete Figure 10 U=1..6 start with native MATLAB/CVX.
% The caller is responsible for single-writer and checkpoint identity checks.
% Each callback stores an accepted boundary, including RGD history increments.
if nargin<4 || isempty(checkpoint),checkpoint=@(~,~)[];end
if nargin<5,resume=[];end
assert(any(strcmp(scheme,{'NoRIS','TwoStage','AO'})) && ismember(sid,0:f.U));
[scene,x,phases,P,target,share]=fig10_shared_inputs(f);
U=f.U;
t=scene.tuned_not_reported;phi0=phases{sid+1};nr=strcmp(scheme,'NoRIS');
assert(t.qt_max_iterations==200 && t.ao_max_iterations==200 && t.rgd_max_iterations==100000);
assert(t.gradient_tolerance==1e-6 && t.relative_tolerance==1e-4);
assert(isequal(size(x.direct_mean),[U,16]) && numel(target)==16-U);
noise=1;budget=100;
if isempty(resume)
    [Q,R,meanH]=strict_hotspot_statistical('moments',x,phi0,nr);
    W=strict_hotspot_statistical('initialize',Q,R,meanH,x.nhu_mean,noise,budget,target);
    [W,proof]=strict_hotspot_ensemble('initialize',Q,R,W,noise,budget,target,sid);
    state=struct('scheme',scheme,'start_id',sid,'W0',W,'W',W,'phi0',phi0,'phi',phi0, ...
        'initial_evaluation',proof.evaluation,'stage','ready','iteration',0,'h',[], ...
        'phase',[],'inner',[],'events',{{}},'stops',{{}},'records',{{}});
    checkpoint('initialize',state);
else
    state=resume;
    assert(strcmp(state.scheme,scheme)&&state.start_id==sid&&isequal(state.phi0,phi0));
end
if strcmp(scheme,'TwoStage') && any(strcmp(state.stage,{'ready','phase'}))
    state.stage='phase';state=do_phase(state,'criterion',x,P,t,checkpoint);
    state.stage='after_phase';checkpoint('two_stage_phase_complete',state);
end
if isempty(state.h)
    [Q,R]=strict_hotspot_statistical('moments',x,state.phi,nr);
    initial=strict_hotspot_statistical('evaluate',Q,R,state.W,noise);
    state.h=initial.hu_sum_rate;state.stage='qt';
end
limit=t.qt_max_iterations;if strcmp(scheme,'AO'),limit=t.ao_max_iterations;end
while state.iteration<limit && ~strcmp(state.stage,'done')
    if strcmp(state.stage,'qt')
        [Q,R]=strict_hotspot_statistical('moments',x,state.phi,nr);
        [candidate,diag]=active_qt(Q,R,state.W,noise,budget,target);
        state.W=candidate;state.records{end+1}=diag;
        state.events{end+1}=struct('W',pack(candidate),'solver',diag.solver, ...
            'solver_status',diag.status,'primal',diag.constraint_max_relative_violation, ...
            'bound',diag.qt_bound_max_violation);
        state.stage='post_qt';checkpoint('qt_accepted',state);
    end
    assert(any(strcmp(state.stage,{'post_qt','ao_phase'})));
    if strcmp(scheme,'AO')
        state.stage='ao_phase';state=do_phase(state,'rate',x,state.W,t,checkpoint);
    end
    [Q,R]=strict_hotspot_statistical('moments',x,state.phi,nr);
    e=strict_hotspot_statistical('evaluate',Q,R,state.W,noise);v=e.hu_sum_rate;
    assert(isfinite(v) && v>=state.h(end)-1e-6,'Original statistical objective decreased');
    state.events{end}.objective=v;
    done=(v-state.h(end))/max(abs(state.h(end)),1e-12)<t.relative_tolerance;
    state.iteration=state.iteration+1;state.h(end+1)=v;
    state.stage='qt';if done||state.iteration==limit,state.stage='done';end
    checkpoint('outer_accepted',state);
end
[Q,R]=strict_hotspot_statistical('moments',x,state.phi,nr);
e=strict_hotspot_statistical('evaluate',Q,R,state.W,noise);
stop=strict_hotspot_termination('relative',state.h,limit,t.relative_tolerance);
stops=[state.stops,{stop}];status=strict_hotspot_termination('scheme',stops,state.records,t);
assert(numel(state.events)==state.iteration && numel(state.h)==state.iteration+1);
phaseOK=nr || max(abs(abs(state.phi).^2-1))<=1e-12;
ok=phaseOK && strict_hotspot_ieee_physical_numeric_gate(e,state.W,noise,budget,U,target);
checks=struct('physical_constraint_pass',ok,'convergence_pass',status.converged, ...
    'solver_primal_pass',status.numerical.solver_primal_pass,'qt_sdr_bound_pass',status.numerical.qt_sdr_bound_pass);
result=struct('scheme',scheme,'start_id',sid,'initial_state',struct('W',pack(state.W0),'phi',pack(phi0)), ...
    'initial_evaluation',state.initial_evaluation,'final_state',struct('W',pack(state.W),'phi',pack(state.phi),'no_ris',nr), ...
    'evaluation',e,'history',state.h,'qt_initial_objective',state.h(1),'events',{state.events}, ...
    'stops',{stops},'checks',checks,'implementation','native MATLAB CVX corrected vector QT with exact geometric-mean objective', ...
    'matlab',version,'input_checks',share,'published_curve_agreement',false,'paper_pass',false);
if strcmp(scheme,'TwoStage')
    result.phase=state.phase;result.history=struct('phase',state.phaseHistory,'QT',state.h);
end
end

function state=do_phase(state,mode,x,param,t,checkpoint)
if strcmp(mode,'rate')
    fg=@(p)strict_hotspot_statistical('rate_gradient',x,p,param,1);
    inc=@(a,b)strict_hotspot_rgd_spectral('rate_increment',x,a,b,param,1);
else
    fg=@(p)strict_hotspot_statistical('criterion_gradient',x,p,param);
    inc=@(a,b)strict_hotspot_rgd_spectral('criterion_increment',x,a,b,param);
end
parent=struct('scheme',state.scheme,'start_id',state.start_id,'outer',state.iteration,'mode',mode, ...
              'initial_phase',state.phi,'parameter',param);
if isempty(state.inner)
    [state.inner,done,stop]=strict_hotspot_rgd_resume_candidate('initialize',fg,inc,t,parent,state.phi);
else
    [state.inner,done,stop]=strict_hotspot_rgd_resume_candidate('advance',fg,inc,t,parent,state.inner,1);
end
while ~done
    [state.inner,done,stop]=strict_hotspot_rgd_resume_candidate('advance',fg,inc,t,parent,state.inner,500);
    if ~done,checkpoint('rgd_accepted',state);end
end
s=state.inner;state.phi=s.phi;state.stops{end+1}=stop;
obs=struct('phi',pack(s.phi),'gradient',pack(s.gradient),'value',s.value, ...
           'iterations',s.iterations,'backtracks',s.backtracks);
if strcmp(mode,'rate')
    state.events{end}.phase=obs;
else
    state.phase=obs;state.phaseHistory=s.history;
end
state.inner=[];
end

function [W,diag]=active_qt(Q,R,W0,noise,power,target)
% On the positive domain the sum of log2 terms is a strictly increasing
% function of the geometric mean. A positive per-HU normalization does
% not change its maximizers. Enforce the positive log domain at output.
U=size(Q,1);
assert(ismember(U,1:6) && isequal(size(W0),[16,16]));
[D,z]=strict_hotspot_statistical('auxiliaries',Q,R,W0,noise);
base=strict_hotspot_statistical('evaluate',Q,R,W0,noise);
scale=1+base.sinr(1:U);
cvx_begin quiet
    variable V(16,16) complex
    expression lower(16)
    for j=1:16
        other=[1:j-1,j+1:16];d=D{j}*sqrt(power/noise);a=z(j,:)*sqrt(noise);
        u=norm(a)*(d*V(:,other));
        lower(j)=2*real(conj(a)*d*V(:,j))-sum_square_abs(u(:))-norm(a)^2;
    end
    if U==1
        maximize(lower(1)/scale)
    else
        maximize(geo_mean((1+lower(1:U))./scale))
    end
    subject to
        sum_square_abs(V(:))<=1;
        lower(U+1:end)>=target(:);
cvx_end
assert(contains(cvx_status,'Solved') && isnumeric(V) && all(isfinite(V(:))), ...
    'QT failed in CVX (%s)',cvx_status);
W=V*sqrt(power);e=strict_hotspot_statistical('evaluate',Q,R,W,noise);
v=strict_hotspot_statistical('qt_bounds',D,z,W,noise);
primal=max([0;e.total_power/power-1;target(:)-e.sinr(U+1:end);target(:)-v(U+1:end)]);
bound=max([0;v-e.sinr]);
assert(primal<=1e-5 && bound<=1e-5 && all(v(1:U)>-1) && e.hu_sum_rate>=base.hu_sum_rate-1e-6, ...
       'Invalid QT candidate (primal=%g, bound=%g)',primal,bound);
diag=struct('solver',cvx_solver,'status',cvx_status,'constraint_max_relative_violation',primal, ...
            'qt_bound_max_violation',bound,'reported_solver_tolerance',cvx_slvtol);
end

function s=pack(z)
s=struct('real',real(z),'imag',imag(z));
end
