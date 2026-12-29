function [q,s]=chapter_native(cfg,index)
% One native stream realization. Seed once before the first call.
t=cfg.tuned_not_reported;
assert(t.initial_hu_sinr==.001 && t.ao_max_iterations==200 && t.qt_max_iterations==200);
assert(t.relative_tolerance==1e-4 && t.gradient_tolerance==1e-6 && t.rgd_max_iterations==5000);
assert(t.randomization_count==1000 && t.monte_carlo_realizations==1000);
s=rng;assert(strcmp(s.Type,'twister') && numel(s.State)==625);
f=strict_hotspot_geometry(cfg);
D=f.direct;G=f.nhu;u=size(D,1);m=numel(f.phi0);
assert(u==6 && m==25 && f.power==100 && f.noise==1 && all(abs(f.nhu_target-10^.3)<1e-14));
H=strict_hotspot_core('effective',D,f.cascade,f.phi0);
req=[t.initial_hu_sinr*ones(u,1);f.nhu_target];
[W0,initial]=chapter_initial([H;G],req);
q=struct('index',index,'before',s.State,'initial',pack(W0),'initial_check',initial,...
    'direct',pack(D),'nhu',pack(G),'cascade',pack(f.cascade),'phi0',pack(f.phi0));
draw=cell(1,t.ao_max_iterations);
for j=1:numel(draw)
    draw{j}=(randn(m+1,t.randomization_count)+1i*randn(m+1,t.randomization_count))/sqrt(2);
end
s=rng;
q.after=s.State;
q.first_draw=pack(draw{1}(1:4,1));q.last_draw=pack(draw{end}(end-3:end,end));
clock=tic;
q.AO=chapter_scheme(f,W0,f.phi0,draw);
aoTime=toc(clock);clear draw;
clock=tic;
[phi,seq,cuts,residual,peak]=chapter_rgd(f,5000);
phaseTime=toc(clock);
q.TwoStage=chapter_scheme(f,W0,phi,[]);
tsTime=toc(clock);
q.phase=struct('trace',seq,'halvings',cuts,'residual',residual,'scalar_max_error',peak,...
    'phi',pack(phi),'stop',strict_hotspot_termination('gradient',residual,numel(cuts),5000,1e-6));
if residual>1e-6
    q.phase.exact=num2hex([real(phi(:));imag(phi(:));seq(:)]);
end
clock=tic;
[W,q.direct_initial_check]=chapter_initial([D;G],req);
q.direct_initial=pack(W);
q.NoRIS=chapter_scheme(f,W,[],[]);
baseTime=toc(clock);
clock=tic;
q.RandRIS=chapter_scheme(f,W0,f.phi0,[]);
randTime=toc(clock);
q.elapsed=[baseTime randTime aoTime q.AO.phase_seconds tsTime phaseTime];
q.stops=[q.AO.stop.converged,q.TwoStage.stop.converged && q.phase.stop.converged,...
    q.NoRIS.stop.converged,q.RandRIS.stop.converged];
assert(isequal(s,rng));
end

function z=pack(x)
z=struct('real',real(x),'imag',imag(x));
end
