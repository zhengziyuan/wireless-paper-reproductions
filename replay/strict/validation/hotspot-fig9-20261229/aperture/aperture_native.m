function [q,s]=aperture_native(cfg,index,standalone)
if nargin<3,standalone=false;end
% Independent Twister realization. Store the common unscaled channels once.
t=cfg.tuned_not_reported;
count=cfg.reported.subsurface_element_count;
assert(ismember(count,4000:4000:28000) && cfg.reported.kappa_satellite_db==12);
assert(t.seed==3309957 && t.initial_hu_sinr==.001 && t.ao_max_iterations==200 && t.qt_max_iterations==200);
assert(t.relative_tolerance==1e-4 && t.gradient_tolerance==1e-6 && t.rgd_max_iterations==5000);
assert(t.randomization_count==1000 && t.monte_carlo_realizations==1000);
s=rng;assert(strcmp(s.Type,'twister') && numel(s.State)==625);
before=s.State;
f=strict_hotspot_geometry(cfg);
D=f.direct;G=f.nhu;u=size(D,1);m=numel(f.phi0);
assert(u==6 && m==25 && f.power==100 && f.noise==1 && all(abs(f.nhu_target-10^.3)<1e-14));
raw=f.cascade;
f.cascade=raw*(count/28000);
H=strict_hotspot_core('effective',D,f.cascade,f.phi0);
req=[t.initial_hu_sinr*ones(u,1);f.nhu_target];
[W0,initial]=chapter_initial([H;G],req);
q=struct('index',index,'count',count,'initial',pack(W0),'initial_check',initial);
draw=cell(1,t.ao_max_iterations);
for j=1:numel(draw)
    draw{j}=(randn(m+1,t.randomization_count)+1i*randn(m+1,t.randomization_count))/sqrt(2);
end
s=rng;
% A digest links exact channel inputs, phase, draw sentinels and both states.
v=[D(:); G(:); raw(:); f.phi0(:);draw{1}(1:4,1);draw{end}(end-3:end,end)];
a=[double(before(:)); double(s.State(:)); real(v); imag(v)];
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(a,'uint8'));
q.shared=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
if count==4000 || standalone
    q.before=before;q.after=s.State;
    q.direct=pack(D);q.nhu=pack(G);q.raw=pack(raw);q.phi0=pack(f.phi0);
end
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
if count==4000 || standalone
    clock=tic;
    [W,q.direct_initial_check]=chapter_initial([D;G],req);
    q.direct_initial=pack(W);
    q.NoRIS=chapter_scheme(f,W,[],[]);
    q.direct_time=toc(clock);
end
clock=tic;
q.RandRIS=chapter_scheme(f,W0,f.phi0,[]);
randTime=toc(clock);
q.times=[randTime aoTime q.AO.phase_seconds tsTime phaseTime];
q.local_stops=[q.AO.stop.converged,q.TwoStage.stop.converged && q.phase.stop.converged,...
    q.RandRIS.stop.converged];
assert(isequal(s,rng));
end
function z=pack(x)
z=struct('real',real(x),'imag',imag(x));
end
