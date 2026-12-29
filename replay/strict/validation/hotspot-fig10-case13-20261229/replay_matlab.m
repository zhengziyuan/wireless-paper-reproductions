function report=replay_matlab(root)
% Verify the saved Python states in MATLAB. This path needs no CVX.
% Run after adding strict/hotspot-satcom to the MATLAB path.
if nargin<1,root=fileparts(mfilename('fullpath'));end
dirPy=fullfile(root,'python');
[~,x,phases,B,target,info]=case13_shared_inputs(fullfile(dirPy,'inputs.json'));
projectors=jsondecode(fileread(fullfile(dirPy,'projectors.json')));
assert(numel(projectors)==15);
Z=cell(1,15);P=eye(16);maxQ=0;minEig=1;
for k=1:15
    assert(projectors(k).user==k-1);
    Z{k}=strict_hotspot_statistical('projector',conj(x.nhu_mean(k,:)),x.nhu_variance(k,:));
    maxQ=max(maxQ,gap(Z{k},decode(projectors(k).P)));
    assert(abs(trace(Z{k})-1)<1e-10 && norm(Z{k}-Z{k}','fro')<1e-12);
    minEig=min(minEig,min(real(eig(Z{k}))));
    P=P-Z{k};
end
for k=1:15
    for j=1:15
        if k~=j,P=P+Z{k}*Z{j};end
    end
end
P=(P+P')/2;
assert(minEig>=-1e-12 && maxQ<1e-10 && gap(P,B)<1e-10);
names={'NoRIS','TwoStage','AO'};
errors=zeros(1,6);nQT=0;nRGD=0;starts=cell(1,6);qos=Inf;bound=0;
for i=1:3
    name=names{i};nr=i==1;
    for sid=0:1
        item=jsondecode(fileread(fullfile(dirPy,sprintf('%s-start%d.json',name,sid))));
        assert(item.start_id==sid && strcmpi(item.scheme,name));
        phi=row(item.initial_state.phi);assert(gap(phi,phases{sid+1})<1e-13);
        W=decode(item.initial_state.W);
        [Q,R]=strict_hotspot_statistical('moments',x,phi,nr);
        ev=strict_hotspot_statistical('evaluate',Q,R,W,1);
        errors(1:3)=max(errors(1:3),compare(ev,item.initial_evaluation));
        assert(strict_hotspot_ieee_physical_numeric_gate(ev,W,1,100,1,target));
        if i==2
            phi=row(item.phase.phi);
            [v,g]=strict_hotspot_statistical('criterion_gradient',x,phi,B);
            errors(4:5)=max(errors(4:5),[gap(g,tangent(item.phase.gradient,phi)),abs(v-item.phase.value)]);
            assert(norm(g)<=1e-6);nRGD=nRGD+1;
        end
        events=item.events;
        for k=1:numel(events)
            if iscell(events),evt=events{k};else,evt=events(k);end
            [Q,R]=strict_hotspot_statistical('moments',x,phi,nr);
            [D,z]=strict_hotspot_statistical('auxiliaries',Q,R,W,1);
            prior=strict_hotspot_statistical('evaluate',Q,R,W,1);
            old=strict_hotspot_statistical('qt_bounds',D,z,W,1);
            errors(6)=max(errors(6),gap(old,prior.sinr));
            W=decode(evt.W);nQT=nQT+1;
            lower=strict_hotspot_statistical('qt_bounds',D,z,W,1);
            next=strict_hotspot_statistical('evaluate',Q,R,W,1);
            qos=min(qos,min(lower(2:end)-target));bound=max(bound,max(lower-next.sinr));
            assert(strict_hotspot_ieee_physical_numeric_gate(next,W,1,100,1,target));
            if i==3
                phi=row(evt.phase.phi);
                [v,g]=strict_hotspot_statistical('rate_gradient',x,phi,W,1);
                errors(4:5)=max(errors(4:5),[gap(g,tangent(evt.phase.gradient,phi)),abs(v-evt.phase.value)]);
                assert(norm(g)<=1e-6);nRGD=nRGD+1;
                [Q,R]=strict_hotspot_statistical('moments',x,phi,nr);
            end
            ev=strict_hotspot_statistical('evaluate',Q,R,W,1);
            errors(2)=max(errors(2),abs(ev.hu_sum_rate-evt.objective));
            assert(ev.hu_sum_rate>=prior.hu_sum_rate-1e-6);
        end
        assert(gap(W,decode(item.final_state.W))<1e-15 && gap(phi,row(item.final_state.phi))<1e-15);
        errors(1:3)=max(errors(1:3),compare(ev,item.evaluation));
        starts{2*i+sid-1}=struct('scheme',name,'start',sid,'power',ev.total_power, ...
            'min_nhu_margin',min(ev.sinr(2:end)-target),'sum_rate',ev.hu_sum_rate,'qt_steps',numel(events));
    end
end
assert(all(errors<[2e-8 1e-9 1e-9 1e-9 1e-9 2e-8]) && qos>=-1e-5 && bound<=1e-5);
report=struct('runtime',version,'shared_inputs',info,'projectors',15,'projector_max_abs',maxQ, ...
    'projector_min_eigenvalue',minEig,'square_max_abs',gap(P,B),'starts',{starts}, ...
    'qt_count',nQT,'phase_endpoints',nRGD,'min_qos_lower_margin',qos,'qt_bound_violation',bound,...
    'max_abs',struct('sinr',errors(1),'objective',errors(2),'power',errors(3), ...
    'gradient',errors(4),'phase_objective',errors(5),'qt_tightness',errors(6)), ...
    'same_state_checks',true,'fresh_optimization',false,'paper_pass',false);
end
function m=decode(obj)
m=complex(obj.real,obj.imag);assert(all(isfinite(m(:))));
end
function x=row(obj)
x=decode(obj);x=x(:).';assert(numel(x)==25 && max(abs(abs(x).^2-1))<=1e-12);
end
function g=tangent(obj,phi)
g=decode(obj);g=g(:).';assert(numel(g)==25 && max(abs(real(conj(phi).*g)))<=1e-12);
end
function d=gap(a,b)
assert(isequal(size(a),size(b)) && all(isfinite(a(:))) && all(isfinite(b(:))));
d=max(abs(a(:)-b(:)));
end
function err=compare(actual,saved)
err=[gap(actual.sinr(:),saved.sinr(:)),abs(actual.hu_sum_rate-saved.hu_sum_rate),abs(actual.total_power-saved.total_power)];
end
