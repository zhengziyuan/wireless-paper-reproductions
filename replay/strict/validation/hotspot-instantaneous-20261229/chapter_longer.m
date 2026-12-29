function item=chapter_longer(cfg,q)
% Additional sensitivity trial. No modification to the 5,000-step record.
assert(~q.stops(2) && q.TwoStage.stop.converged && ~q.phase.stop.converged);
assert(q.phase.residual>1e-6 && numel(q.phase.halvings)==5000);
s=rng;
assert(strcmp(s.Type,'twister'));
s.State=uint32(q.before(:));rng(s);
f=strict_hotspot_geometry(cfg);
for name={'direct','cascade','nhu','phi0'}
    k=name{1};A=f.(k);B=unpack(q.(k));
    assert(max(abs(A(:)-B(:)))<1e-13);
end
H=strict_hotspot_core('effective',f.direct,f.cascade,f.phi0);
[W,cert]=chapter_initial([H;f.nhu],[.001*ones(6,1);f.nhu_target]);
assert(max(abs(W-unpack(q.initial)),[],'all')<1e-13);
x=hex2num(char(q.phase.exact));
phi=x(1:25)+1i*x(26:50);seq=x(51:end);
assert(numel(seq)==5001 && max(abs(seq-q.phase.trace(:)))<1e-12);
assert(max(abs(phi-unpack(q.phase.phi)))<1e-13);
prev=struct('phi',phi,'trace',seq,'halvings',q.phase.halvings,'residual',q.phase.residual);
[p,y,z,e,peak]=chapter_rgd(f,100000,prev);
assert(numel(y)==numel(z)+1 && isequal(seq,y(1:5001)) && isequal(prev.halvings(:),z(1:5000)));
item=struct('index',q.index,'initial_check',cert,'TwoStage',chapter_scheme(f,W,p,[]),...
    'phase',struct('phi',struct('real',real(p),'imag',imag(p)),'trace',y,'halvings',z,...
    'scalar_max_error',peak,'residual',e),'prefix_error',0);
end

function x=unpack(p)
x=p.real+1i*p.imag;
end
