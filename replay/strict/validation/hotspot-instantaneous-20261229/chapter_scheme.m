function q=chapter_scheme(f,W,phi,draw)
% Shared beam loop. Draws present only for the simultaneous update.
u=size(f.direct,1);
mode=~isempty(draw);
assert(~mode || numel(draw)==200);
G=f.nhu;H=channel(f,phi);
obs=sample(H,f,W);seq=obs(2);
active=zeros(200,9);phase=zeros(200,13);y=[];clock=0;
endpoint=struct('b20',[],'b100',[]);
for iter=1:200
    [W,y,active(iter,:)]=chapter_active(H,G,W,terms(H,W),f.nhu_target,y);
    if mode
        timer=tic;
        [phi,phase(iter,:)]=chapter_passive(f.direct,f.cascade,phi,W,terms(H,W),draw{iter});
        clock=clock+toc(timer);
        H=channel(f,phi);
    end
    obs=sample(H,f,W);
    assert(obs(2)>=seq(end)-1e-5);
    seq(end+1)=obs(2); %#ok<AGROW>
    if mode && (iter==20 || iter==100)
        endpoint.(sprintf('b%d',iter))=struct('observation',obs,'w',pack(W),'phi',pack(phi));
    end
    if (seq(end)-seq(end-1))/max(abs(seq(end-1)),1e-12)<1e-4,break;end
end
s=strict_hotspot_termination('relative',seq,200,1e-4);
q=struct('w',pack(W),'observation',obs,'active',active(1:iter,:),'history',seq,'stop',s);
if mode
    q.phi=pack(phi);q.endpoints=endpoint;q.phase=phase(1:iter,:);q.phase_seconds=clock;
end
assert(numel(obs)==2+u+size(G,1));
end

function H=channel(f,phi)
if isempty(phi)
    H=f.direct;
else
    H=strict_hotspot_core('effective',f.direct,f.cascade,phi);
end
end

function p=pack(v)
p=struct('real',real(v),'imag',imag(v));
end

function v=sample(H,f,W)
s=strict_hotspot_core('evaluate',H,f.nhu,W,1);
u=size(H,1);
v=[s.total_power,s.hu_sum_rate,s.sinr(:).'];
assert(all(isfinite(v)) && s.total_power-f.power<1e-5 && max(f.nhu_target(:)-v(u+3:end).')<1e-5,'physical conditions');
end

function a=terms(H,W)
Z=H*W;u=size(H,1);d=diag(Z(:,1:u));Z(1:u+1:u*u)=0;
a=d./(1+sum(abs(Z).^2,2));
end
