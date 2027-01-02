function summary=check_polish(folder,switchfile,inputfile)
%CHECK_POLISH Base MATLAB verification of the 24 settings and all three methods.
% Rebuild every archived endpoint using dense matrices. Check all 150 angular
% components of each winning fixed Lagrangian by central differences.
% A third argument supplies geometric phasors and gains for a matched check.
shared=[];
if nargin>=3 && ~isempty(inputfile), shared=jsondecode(fileread(inputfile)); end
if nargin<1 || isempty(folder), folder=fullfile(fileparts(mfilename('fullpath')),'records'); end
before=path;
cleanup=onCleanup(@()path(before));
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin')
summary=struct('settings',0,'paths',0,'endpoints',0,'winners',0,...
    'angle_components',0,'max_endpoint',zeros(1,7),'max_gradient',zeros(1,5),...
    'terminal_phase_discrepancy',0,'step',2e-5);
if ~isempty(shared)
    summary.same_input=struct('passes',0,'disagreements',0,'mr_winners',0,'mr_covered',0,...
        'extra_components',0,'extra_error',0,'geometry_error',zeros(1,2));
end
for id=[35:46,55:66]
    summary.settings=summary.settings+1;
    for method={'AP-AO','MR-S-TS','MR-TTS-TS'}
        tag=sprintf('M%03d',id);
        filename=fullfile(folder,[tag '-' method{1} '.json']);
        item=jsondecode(fileread(filename));
        assert(strcmp(item.method,method{1}) && strcmp(member(item,'case'),tag))
        cfg=item.settings;
        assert(cfg.single==0 && cfg.signed && cfg.cells==25 && cfg.power==50)
        assert(cfg.leo_db==20*(id<50) && cfg.ground_db==10)
        assert(abs(cfg.limit-(mod(id-35,20)+1)/100)<1e-12)
        [data,phaseError]=make(cfg,shared);
        if ~isempty(shared)
            summary.same_input.geometry_error=max(summary.same_input.geometry_error,data.input_error);
        end
        summary.terminal_phase_discrepancy=max(summary.terminal_phase_discrepancy,phaseError);
        keys=fieldnames(item.paths);
        values=zeros(size(keys));
        for j=1:numel(keys)
            attempt=item.paths.(keys{j});
            a=attempt.start;
            b=member(attempt,'end');
            assert(b.value>=a.value-1e-10)
            values(j)=b.value;
            summary.paths=summary.paths+1;
            for p={a,b}
                [~,diff]=review(data,method{1},p{1});
                assert(all(isfinite(diff)))
                summary.max_endpoint=max(summary.max_endpoint,diff);
                summary.endpoints=summary.endpoints+1;
            end
        end
        rec=member(item.paths.(item.selected),'end');
        assert(abs(max(values)-rec.value)<1e-10)
        [v,~]=review(data,method{1},rec);
        [g,observed]=central(data,method{1},rec,v,item.probes.selected.dense.expected,item.selected_gradient,summary.step);
        assert(all(isfinite(g)))
        summary.max_gradient=max(summary.max_gradient,g);
        summary.angle_components=summary.angle_components+numel(rec.angles);
        summary.winners=summary.winners+1;
        if ~isempty(shared)
            mark=summary.same_input;
            isAP=strcmp(method{1},'AP-AO');
            ok=observed(1)<=5e-8 && (~isAP || observed(3)<=5e-6);
            mark.passes=mark.passes+ok;
            mark.disagreements=mark.disagreements+(ok~=rec.balanced);
            if ~isAP
                mark.mr_winners=mark.mr_winners+ok;
                covered=ok;
                if ~ok
                    % Include the other path only when it is within one micro-unit.
                    for l=1:numel(keys)
                        alt=member(item.paths.(keys{l}),'end');
                        if alt.balanced && alt.value>=rec.value-1e-6
                            [w,~]=review(data,method{1},alt);
                            [~,u]=central(data,method{1},alt,w,[],[],summary.step);
                            mark.extra_components=mark.extra_components+numel(alt.angles);
                            mark.extra_error=max(mark.extra_error,max(abs(u(1:2)-[alt.gradient_inf,alt.gradient_l2])));
                            covered=covered || u(1)<=5e-8;
                        end
                    end
                end
                mark.mr_covered=mark.mr_covered+covered;
            end
            summary.same_input=mark;
        end
    end
end
assert(summary.winners==72 && summary.angle_components==10800)
wide=fullfile(fileparts(folder),'wide.json');
if isfile(wide)
    item=jsondecode(fileread(wide));
    s=item.settings;
    assert(strcmp(member(item,'case'),'M054') && s.cells==45 && s.leo_db==20)
    [data,phaseError]=make(s,shared);
    if ~isempty(shared)
        summary.same_input.geometry_error=max(summary.same_input.geometry_error,data.input_error);
    end
    a=item.paths.own.start;
    b=member(item.paths.own,'end');
    [~,initial]=review(data,'AP-AO',a);
    [v,final]=review(data,'AP-AO',b);
    g=central(data,'AP-AO',b,v,item.probes.selected.dense.expected,item.selected_gradient,summary.step);
    summary.wide=struct('endpoints',2,'components',numel(b.angles),'max_endpoint',max(initial,final),...
        'max_gradient',g,'terminal_phase_discrepancy',phaseError);
    assert(max([initial,final,g])<1e-5 && phaseError<1e-5)
end
eqfile=fullfile(fileparts(folder),'equilibria.json');
if isfile(eqfile)
    entries=jsondecode(fileread(eqfile));
    b=struct('endpoints',0,'components',0,'max_endpoint',zeros(1,7),'max_gradient',zeros(1,5),...
        'terminal_phase_discrepancy',0);
    if ~isempty(shared), b.passes=0; b.largest=zeros(1,3); end
    ids=[35:46,55:66];
    if isfile(wide), ids=[ids,54]; end
    assert(numel(entries)==numel(ids))
    for i=1:numel(entries)
        entry=entries(i);
        tag=sprintf('M%03d',ids(i));
        assert(strcmp(entry.name,tag))
        if ids(i)==54
            item=jsondecode(fileread(wide));
        else
            item=jsondecode(fileread(fullfile(folder,[tag '-AP-AO.json'])));
        end
        start=member(item.paths.(item.selected),'end');
        assert(abs(start.value-entry.initial)<1e-7)
        [d,phaseError]=make(item.settings,shared);
        [v,diff]=review(d,'AP-AO',entry.final);
        [g,observed]=central(d,'AP-AO',entry.final,v,[],entry.gradient,summary.step);
        if ~isempty(shared)
            b.passes=b.passes+(observed(1)<=5e-8 && observed(3)<=1e-7);
            b.largest=max(b.largest,observed);
        end
        assert(all(isfinite([diff,g,phaseError])))
        b.endpoints=b.endpoints+1;
        b.components=b.components+numel(entry.gradient);
        b.max_endpoint=max(b.max_endpoint,diff);
        b.max_gradient=max(b.max_gradient,g);
        b.terminal_phase_discrepancy=max(b.terminal_phase_discrepancy,phaseError);
    end
    assert(max([b.max_endpoint,b.max_gradient])<1e-5 && b.terminal_phase_discrepancy<1e-5)
    summary.rebalanced=b;
end
if nargin<2 || isempty(switchfile), switchfile=fullfile(fileparts(folder),'switch-trials.json'); end
if isfile(switchfile)
    items=jsondecode(fileread(switchfile));
    s=struct('records',numel(items),'complete',0,'endpoints',0,'max_endpoint',zeros(1,7));
    for i=1:numel(items)
        if iscell(items), test=items{i}; else, test=items(i); end
        if ~isfield(test,'states') || isempty(test.states), continue, end
        tag=member(test,'case');
        assert(any(strcmp(tag,arrayfun(@(j)sprintf('M%03d',j),[35:46 55:66],'UniformOutput',false))))
        item=jsondecode(fileread(fullfile(folder,[tag '-AP-AO.json'])));
        [d,~]=make(item.settings,shared);
        assert(numel(test.states)==3)
        s.complete=s.complete+1;
        for j=1:3
            [~,diff]=review(d,'AP-AO',test.states(j));
            assert(all(isfinite(diff)) && max(diff)<1e-5)
            s.max_endpoint=max(s.max_endpoint,diff);
            s.endpoints=s.endpoints+1;
        end
    end
    summary.changes=s;
end
assert(summary.terminal_phase_discrepancy<1e-5)
assert(max(summary.max_endpoint)<1e-5 && max(summary.max_gradient)<1e-5)
end

function [d,phaseError]=make(s,shared)
x=six_links(s);
% Positive array offsets with the positive-distance channel column. The
% receiving panel normal points at its own terminal. Pythagoras is exact.
lat=[-2 -2 0 0 2 2].';
range=2*6378000*cosd(lat)*sind(.0005);
q=0:s.cells-1;
cols=s.cells/5;
leg=sqrt(range.^2+floor(q/cols).^2+mod(q,cols).^2);
K=10^(s.leo_db/10);
A=10^(s.ground_db/10);
d.rv=.004/(1+A);
r=exp(80i*pi*leg);
if ~isempty(shared)
    tag=sprintf('m%d',s.cells);
    links=shared.(tag);
    mismatch=[0,0];
    for name={'a','d','b','r','gd','gr','t'}
        key=name{1};
        sample=links.(key);
        q=complex(sample.re,sample.im);
        if any(strcmp(key,{'b','gd','gr'})), q=conj(q); end
        if strcmp(key,'r')
            ref=r;
            r=q;
        else
            ref=x.(key);
            x.(key)=q;
        end
        assert(isequal(size(q),size(ref)) && max(abs(abs(q(:))-1))<1e-12)
        mismatch(1)=max(mismatch(1),max(abs(q(:)-ref(:))));
    end
    for name={'nn','nr','gn','gr','ng'}
        key=name{1};
        q=links.gain.(key);
        if strcmp(key,'gr'), key='gr_gain'; end
        ref=x.(key);
        assert(isequal(size(q),size(ref)) && min(q(:))>0)
        mismatch(2)=max(mismatch(2),max(abs(q(:)./ref(:)-1)));
        x.(key)=q;
    end
    assert(mismatch(1)<1e-5 && mismatch(2)<1e-7)
    d.input_error=mismatch;
end
d.r=sqrt(A*d.rv)*r;
phaseError=max(abs(exp(80i*pi*range)-x.r(:,1)));
d.g0=sqrt((1000/1001)*x.gn).*conj(x.gd);
d.gr=sqrt((1000/1001)*x.gr_gain).*conj(x.gr);
d.noise=1+(x.gn+x.gr_gain*s.cells*d.rv*(A+1001))/1001;
d.cells=s.cells;
d.limit=s.limit;
d.power=s.power;
for j=1:3
    t=reshape(x.t(j,:),16,1);
    d.gt(:,:,j)=x.ng(j)/(1+K)*(eye(16)+K*(t*t'));
    for k=1:6
        av=x.nr(j,k)/(1+K);
        d.base(:,k,j)=sqrt(K*x.nn(j,k)/(1+K))*reshape(x.d(j,k,:),16,1);
        U=sqrt(K*av)*reshape(x.a(j,k,:),16,1)*conj(reshape(x.b(j,k,:),1,s.cells));
        B=d.rv*(U*U');
        f=x.nn(j,k)/(1+K)+av*s.cells*.004;
        d.U(:,:,k,j)=U;
        d.cov(:,:,k,j)=B+f*eye(16);
        d.B(:,:,k,j)=B;
        d.trace(k,j)=real(trace(B));
        d.bb(k,j)=norm(B,'fro')^2;
        d.av(k,j)=av;
        d.f(k,j)=f;
        d.f2(k,j)=f^2+av^2*s.cells*d.rv^2*(1+2*A);
    end
end
end

function [v,diff]=review(d,method,p)
assert(isequal(size(p.angles),[6 d.cells]) && all(isfinite(p.angles),'all'))
assert(isequal(size(p.coeff),[3 6]) && min(p.coeff(:))>=0)
assert(min([p.rho(:);p.t(:)])>=0 && abs(sum(p.rho)-1)<1e-9 && abs(sum(p.t)-1)<1e-9)
v=evaluate(d,method,p,p.angles,[]);
sinr=v.S./v.D;
diff=[max(abs(sinr-p.sinr(:))),abs(min(sinr)-p.value),abs(v.upper-p.upper),...
    max(abs(v.P-p.power(:))),abs(v.G-p.gt),max(0,max(v.P)-d.power),max(0,v.G-d.limit)];
end

function v=evaluate(d,method,p,theta,frozen)
ap=strcmp(method,'AP-AO');
fast=strcmp(method,'MR-TTS-TS');
r=d.r.*exp(1i*theta);
v.offset=d.noise+abs(d.g0+sum(r.*d.gr,2)).^2;
lam=p.t(:)./v.offset;
rho=p.rho(:);
total=v.offset;
v.S=zeros(6,1);
v.P=zeros(3,1);
v.G=0;
bound=0;
for j=1:3
    H=d.base(:,:,j);
    Q=d.cov(:,:,:,j);
    own=zeros(6,1);
    for k=1:6
        cascade=d.U(:,:,k,j)*r(k,:).';
        h=H(:,k)+cascade;
        H(:,k)=h;
        Q(:,:,k)=Q(:,:,k)+h*h';
        if fast
            q=norm(h)^2+d.trace(k,j);
            q2=q^2+d.bb(k,j)+2*real(h'*d.B(:,:,k,j)*h);
            mix=q*d.f(k,j)+d.av(k,j)*d.rv*(d.trace(k,j)+2*real(h'*cascade));
            own(k)=q2+34*mix+272*d.f2(k,j);
        end
    end
    flat=reshape(Q,256,6);
    if ap && isempty(frozen)
        R=reshape(flat*lam,16,16)+rho(1)*d.gt(:,:,j)/d.limit+rho(j+1)*eye(16)/d.power;
        W=R\H;
        W=W./vecnorm(W);
    elseif ap
        W=frozen.W(:,:,j);
    else
        W=H;
    end
    v.W(:,:,j)=W;
    for k=1:6
        if fast
            beamCov=Q(:,:,k);
            desired=real(trace(beamCov))^2;
        else
            beamCov=W(:,k)*W(:,k)';
            desired=abs(H(:,k)'*W(:,k))^2;
        end
        watts=real(trace(beamCov));
        leak=real(trace(d.gt(:,:,j)*beamCov));
        mixed=real(flat'*beamCov(:));
        if fast, mixed(k)=own(k); end
        if isempty(frozen)
            cost=lam.'*mixed+rho(1)*leak/d.limit+rho(j+1)*watts/d.power;
            bound=max(bound,lam(k)*desired/cost);
        end
        w=p.coeff(j,k);
        total=total+w*mixed;
        v.S(k)=v.S(k)+w*desired;
        v.P(j)=v.P(j)+w*watts;
        v.G=v.G+w*leak;
    end
end
v.D=total-v.S;
assert(all(v.D>0))
if isempty(frozen)
    assert(bound>0 && bound<1)
    v.upper=bound/(1-bound);
end
end

function [diffs,observed]=central(d,method,p,v,expected,gradient,h)
lam=p.t(:)./v.offset;
price=p.rho(:)./[d.limit;repmat(d.power,3,1)];
g=zeros(6,d.cells);
own=g;
for j=1:numel(p.angles)
    above=p.angles;
    below=above;
    above(j)=above(j)+h;
    below(j)=below(j)-h;
    plus=evaluate(d,method,p,above,v);
    minus=evaluate(d,method,p,below,v);
    deltaS=plus.S-minus.S;
    deltaD=plus.D-minus.D;
    deltaR=[plus.G-minus.G;plus.P-minus.P];
    g(j)=(lam.'*(deltaS-p.value*deltaD)-p.value*(price.'*deltaR))/(2*h*(lam.'*v.D));
    if strcmp(method,'AP-AO')
        k=mod(j-1,6)+1;
        own(j)=(plus.S(k)/plus.D(k)-minus.S(k)/minus.D(k))/(2*h);
    end
end
observed=[max(abs(g(:))),norm(g,'fro'),max(vecnorm(own,2,2))];
if isempty(gradient), diffs=[]; return, end
probe=reshape(cos(.371*(1:numel(g))),d.cells,6).';
if isempty(expected), expected=sum(probe.*gradient,'all')/norm(probe,'fro'); end
dotError=abs(sum(probe.*g,'all')/norm(probe,'fro')-expected);
blockError=0;
if strcmp(method,'AP-AO')
    blockError=abs(max(vecnorm(own,2,2))-p.ap_max_block);
end
diffs=[abs(max(abs(g(:)))-p.gradient_inf),abs(norm(g,'fro')-p.gradient_l2),dotError,blockError,max(abs(gradient-g),[],'all')];
end

function y=member(s,key)
if isfield(s,key)
    y=s.(key);
else
    y=s.(matlab.lang.makeValidName(key));
end
end
