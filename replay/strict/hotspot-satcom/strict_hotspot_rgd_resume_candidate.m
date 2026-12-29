function [state,done,stop]=strict_hotspot_rgd_resume_candidate(action,fg,increment,settings,parent,varargin)
% Experimental accepted-iteration boundary. NOT connected to a paper run.
% The caller must durably save each returned state and bind parent to the
% immutable model, all ancestor AO/QT state and the solver runtime. No
% partial Armijo step is a checkpoint; interruption replays that step.
assert(isstruct(settings)&&isscalar(settings)&&isfield(settings,'rgd_max_iterations')&& ...
    isfield(settings,'gradient_tolerance'));
assert(isscalar(settings.rgd_max_iterations)&&isfinite(settings.rgd_max_iterations)&& ...
    settings.rgd_max_iterations>=1&&fix(settings.rgd_max_iterations)==settings.rgd_max_iterations);
assert(isscalar(settings.gradient_tolerance)&&isfinite(settings.gradient_tolerance)&&settings.gradient_tolerance>0);
assert(isstruct(parent)&&isscalar(parent)&&~isempty(fieldnames(parent)),'A bound parent contract is required');
assert(isa(fg,'function_handle')&&isa(increment,'function_handle'));
switch action
    case 'initialize'
        assert(numel(varargin)==1);phi=varargin{1};phi=phi(:).';
        [value,g]=fg(phi);
        state=struct('schema','rgd-accepted-boundary-candidate-v1','parent',parent,'settings',settings, ...
            'phi',phi,'value',value,'gradient',g,'history',value,'seed',1/max(norm(g),realmin), ...
            'iterations',0,'backtracks',0,'rng',rng());
    case 'advance'
        assert(numel(varargin)==2);state=varargin{1};limit=varargin{2};
        assert(isscalar(limit)&&isfinite(limit)&&limit>=1&&fix(limit)==limit,'Invalid accepted-iteration batch size');
        validate_state(state,settings,parent);
        % Restore only after all contract checks. The parent must restore its
        % own state and prohibit concurrent or independently consumed RNG.
        rng(state.rng);
        for n=1:limit
            if state.iterations>=settings.rgd_max_iterations||sqrt(sum(abs(state.gradient).^2))<=settings.gradient_tolerance,break;end
            phi=state.phi;g=state.gradient;norm2=sum(abs(g).^2);alpha=state.seed;accepted=false;
            backtracks=state.backtracks;
            for search=1:60
                trialphi=phi+alpha*g;trialphi=trialphi./abs(trialphi);delta=increment(phi,trialphi);
                if delta>=1e-4*alpha*norm2,accepted=true;break;end
                alpha=alpha/2;backtracks=backtracks+1;
            end
            assert(accepted,'Original RGD exact-increment Armijo exhausted; no stop or gate relaxed');
            [trial,newg]=fg(trialphi);step=angle(conj(phi).*trialphi);
            oldtheta=real(conj(1i*phi).*g);newtheta=real(conj(1i*trialphi).*newg);
            curvature=sum(step.*(oldtheta-newtheta));distance=sum(step.^2);
            it=state.iterations+1;
            if curvature>0&&distance>0
                yy=sum((oldtheta-newtheta).^2);if mod(it,2)==1,seed=curvature/yy;else,seed=distance/curvature;end
            else,seed=2*alpha;end
            state.seed=min(max(seed,1e-12),1e12);state.phi=trialphi;state.value=trial;state.gradient=newg;
            state.history(end+1)=trial;state.iterations=it;state.backtracks=backtracks;state.rng=rng(); %#ok<AGROW>
        end
    otherwise,error('Unknown RGD resume candidate action');
end
validate_state(state,settings,parent);
done=state.iterations>=settings.rgd_max_iterations||sqrt(sum(abs(state.gradient).^2))<=settings.gradient_tolerance;
stop=[];
if done
    stop=strict_hotspot_termination('gradient',norm(state.gradient),state.iterations,settings.rgd_max_iterations,settings.gradient_tolerance);
    stop.numerical_controls='original_RGD_direction_retraction_Armijo_with_alternating_BB1_BB2_positive_step_seeds_and_exact_polynomial_increment';
    stop.total_backtracks=state.backtracks;stop.gradient_threshold_unchanged=true;
end
end

function validate_state(state,settings,parent)
required={'schema','parent','settings','phi','value','gradient','history','seed','iterations','backtracks','rng'};
assert(isstruct(state)&&isscalar(state)&&all(isfield(state,required))&& ...
    strcmp(state.schema,'rgd-accepted-boundary-candidate-v1')&&isequaln(state.parent,parent)&&isequaln(state.settings,settings), ...
    'RGD checkpoint contract mismatch');
assert(isscalar(state.iterations)&&isfinite(state.iterations)&&state.iterations>=0&& ...
    fix(state.iterations)==state.iterations&&state.iterations<=settings.rgd_max_iterations);
assert(isrow(state.phi)&&isrow(state.gradient)&&isequal(size(state.phi),size(state.gradient))&& ...
    ~isempty(state.phi)&&all(isfinite(state.phi))&&all(isfinite(state.gradient)));
assert(isscalar(state.value)&&isfinite(state.value)&&isrow(state.history)&& ...
    numel(state.history)==state.iterations+1&&all(isfinite(state.history))&&isequaln(state.value,state.history(end)));
assert(isscalar(state.seed)&&isfinite(state.seed)&&state.seed>0&&isscalar(state.backtracks)&& ...
    isfinite(state.backtracks)&&state.backtracks>=0&&fix(state.backtracks)==state.backtracks);
assert(isstruct(state.rng)&&isscalar(state.rng)&&all(isfield(state.rng,{'Type','Seed','State'})));
end
