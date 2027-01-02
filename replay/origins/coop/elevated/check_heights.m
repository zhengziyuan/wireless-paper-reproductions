function report = check_heights(folder)
%CHECK_HEIGHTS Independent MATLAB reconstruction of all 768 raised designs.
%   CHECK_HEIGHTS uses the small public archive beside this file.
%   CHECK_HEIGHTS(folder) accepts a new directory from deploy.py.
%   Units: metres, watts, linear SINR, leakage in noise powers.
if nargin < 1
    folder = fileparts(mfilename('fullpath'));
end
index = jsondecode(fileread(fullfile(folder,'geometry.json')));
assert(numel(index.sites)==12 && index.leo_slots==240 && index.segments_per_site==6291)
report = struct('release',version('-release'),'backoff',.999999);
for code = 'AB'
    receiver = 6;
    if code=='B', receiver = 1.5; end
    [sites,out] = survey(index.sites,code,receiver);
    if code=='A'
        reference = sites;
    else
        report.gauge_error_rad = relative_phase(reference,sites,index.B_vs_A);
    end
    out.maxima = zeros(1,7);
    out.padded_slack = [inf inf];
    out.intermediate_policies = 0;
    out.intermediate_maxima = zeros(1,7);
    out.intermediate_rate_error = 0;
    out.rate_error = 0;
    out.cases = 0;
    out.endpoints = 0;
    out.arrays = zeros(1,5);
    out.threshold_checks = 0;
    seen = false(5,2,12);
    for first = 0:20:100
        name = sprintf('cases-%03d-%03d.json',first,first+20);
        rows = jsondecode(fileread(fullfile(folder,'states',code,name)));
        assert(numel(rows)==20)
        for i = 1:numel(rows)
            row = item(rows,i);
            s = row.settings;
            assert(strcmp(row.profile,code) && s.signed && s.cells==25)
            assert(s.ground_db==10 && ismember(s.leo_db,[0 20]) && row.attempts==3)
            if s.single==0
                block = 1;
                shape = [4 4];
                assert(s.power==50 && startsWith(row.key,'M'))
                count = 8;
            else
                assert(s.power==150 && ismember(s.single,[1.25 2.5]) && startsWith(row.key,'S'))
                shape = [6 8];
                if isfield(s,'antenna_rows') && ~isempty(s.antenna_rows)
                    assert(s.antenna_rows==4)
                    shape = [4 12];
                end
                block = 2 + 2*(s.single==2.5) + (shape(1)==4);
                count = 2;
            end
            j = 1 + (s.leo_db==20);
            cap = round(100*s.limit);
            assert(1<=cap && cap<=12 && abs(s.limit-cap/100)<1e-14 && ~seen(block,j,cap))
            if block==1
                index_expected = 35+20*(s.leo_db==0)+cap-1;
                prefix = 'M';
            else
                index_expected = 48*(s.leo_db==20)+4*(cap-1)+block-2;
                prefix = 'S';
            end
            assert(row.id==index_expected && strcmp(row.key,sprintf('%c%03d',prefix,index_expected)))
            seen(block,j,cap) = true;
            out.cases = out.cases+1;
            out.arrays(block) = out.arrays(block)+1;
            x = rebuild(sites,s,shape);
            labels = fieldnames(row.methods);
            assert(numel(labels)==count && all(ismember({'AP_AO','MR_TTS_TS'},labels)))
            for k = 1:count
                [err,slack,rate] = evaluate(row,labels{k},x,report.backoff);
                assert(all(isfinite([err slack rate])))
                out.maxima = max(out.maxima,err);
                out.padded_slack = min(out.padded_slack,slack);
                out.rate_error = max(out.rate_error,rate);
                out.endpoints = out.endpoints+1;
                out.threshold_checks = out.threshold_checks+6;
            end
            if isfield(row.corrections,'AP_AO')
                log = row.corrections.AP_AO;
                for ie = 1:numel(log)
                    event = item(log,ie);
                    if ~isfield(event,'witnesses') || isempty(event.witnesses), continue, end
                    assert(s.single>0 && strcmp(event.chosen,'balanced'))
                    for role = {'initial','balanced'}
                        kind = role{1};
                        z = event.witnesses.(kind);
                        z.angles = event.angles;
                        label = ['AP_' kind];
                        copy = row;
                        copy.methods.(label) = z;
                        [err,slack,rate] = evaluate(copy,label,x,report.backoff);
                        assert(all(isfinite([err slack rate])) && min(slack)>0)
                        out.intermediate_maxima = max(out.intermediate_maxima,err);
                        out.intermediate_rate_error = max(out.intermediate_rate_error,rate);
                        out.intermediate_policies = out.intermediate_policies+1;
                    end
                end
            end
        end
    end
    assert(all(seen(:)) && all(out.arrays==24) && out.cases==120 && out.endpoints==384)
    assert(max(out.maxima)<5e-4 && out.rate_error<5e-5 && min(out.padded_slack)>0)
    assert(max(out.intermediate_maxima)<5e-4 && out.intermediate_rate_error<5e-5)
    report.(code) = out;
end
end

function err = relative_phase(a,b,witness)
% First LEO transmit element, via/direct field ratio relative to GEO.
sat = [-2.5 0 1.25 2.5];
G = position(0,100,36000000);
err = 0;
assert(witness.comparisons==600 && witness.max_residual_rad<1e-5)
for i = 1:6
    rec = item(witness.rows,i);
    assert(rec.user==i && isequal(a(i).corner,b(i).corner))
    p = a(i).corner;
    near = a(i).receiver;
    low = b(i).receiver;
    move = b(i).shifts-a(i).shifts;
    geo = norm(near-G)-norm(low-G);
    peak = 0;
    turn = 0;
    for j = 1:4
        s = position(sat(j),100,550000);
        r = norm(near-s)-norm(low-s)-geo;
        t = (direction(G-p)-direction(s-p)).'*move;
        peak = max(peak,max(abs(angle(phasor(r+t)))));
        turn = max(turn,max(abs(angle(phasor(t)))));
        err = max(err,abs(angle(phasor(r)*exp(-1i*rec.corner_rad(j)))));
    end
    err = max([err abs(peak-rec.max_abs_rad) abs(turn-rec.max_mount_rad)]);
end
assert(err<1e-5)
end

function v = item(a,j)
if iscell(a), v=a{j}; else, v=a(j); end
end

function p = position(phi,lambda,h)
p = (6378000+h)*[cosd(phi)*cosd(lambda);cosd(phi)*sind(lambda);sind(phi)];
end

function y = direction(x)
y = x./vecnorm(x);
end

function [q,edges,E] = offsets(n,v,d,r,c)
n = direction(n);
b = direction(cross(n,v));
E = [cross(b,n) b];
ix = 0:r*c-1;
q = E * ([floor(ix/c);mod(ix,c)]*d);
edges = E*([0 0 r r;0 c 0 c]-.5)*d;
end

function h = minimum(p,X)
% Segment lengths may differ by six orders of magnitude.
v = X-p;
a = max(0,min(1,-sum(p.*v)./sum(v.^2)));
h = min(vecnorm(p+v.*a))-6378000;
end

function [sites,out] = survey(rows,code,height)
lat = [-2 -2 0 0 2 2];
lon = [102 100 100 102 102 100];
G = position(0,100,36000000);
GT = position(0,100,0);
angles = [-2.5 0 1.25 2.5];
S = zeros(3,4);
for j = 1:4
    S(:,j) = position(angles(j),100,550000);
end
layouts = [-2.5 4 4;0 4 4;2.5 4 4;1.25 6 8;1.25 4 12;2.5 6 8;2.5 4 12];
sources = G;
corners = G;
for j = 1:size(layouts,1)
    L = position(layouts(j,1),100,550000);
    [q,f] = offsets(-L,[1;0;0],.25,layouts(j,2),layouts(j,3));
    sources = [sources L+q]; %#ok<AGROW>
    corners = [corners L+f]; %#ok<AGROW>
end
assert(size(sources,2)==241)
out.gt_clearance_m = minimum(GT,sources);
assert(abs(out.gt_clearance_m)<1e-7 && min(direction(GT).' * ([sources corners]-GT))>0)
out.geometry_error_m = 0;
out.certificate_error = 0;
out.factor_error = 0;
out.obtuse = 0;
out.pattern_error = 0;
out.min_clearance_m = inf(1,5);
for i = 1:6
    rec = item(rows,i+6*(code=='B'));
    assert(rec.user==i && strcmp(rec.profile,code))
    y = position(lat(i),lon(i),height);
    p = position(lat(i),lon(i)+.001,6);
    u = direction(y-p);
    L = direction(S-p);
    assert(max(abs(rec.ray_dot(:)-L.'*u))<1e-8)
    out.obtuse = out.obtuse+sum(L.'*u<0);
    out.pattern_error = max([out.pattern_error,abs(rec.user_geo_pattern-pattern(y-G,GT-G)), ...
        abs(rec.panel_geo_pattern-pattern(p-G,GT-G))]);
    w = rec.weights(:);
    assert(numel(w)==4 && min(w)>=0 && abs(sum(w)-1)<1e-11)
    d = L*w;
    H = (norm(d)+u.'*d)/2;
    n = direction(u+direction(d));
    toward = [L direction(G-p)].'*n;
    assert(min(toward)>0 && u.'*n>0)
    z = toward*(u.'*n);
    out.certificate_error = max([out.certificate_error,abs(H-min(z(1:4))), ...
        abs(H-rec.upper),abs(min(z(1:4))-rec.lower),max(abs(n-rec.normal(:)))]);
    out.factor_error = max([out.factor_error;abs(z-[rec.leo_factor(:);rec.geo_factor])]);
    [q,f,E] = offsets(n,[0;0;1],1,5,5);
    frame = norm(p+E*max(-.5,min(4.5,-E.'*p)))-6378000;
    lower = min(direction(p).' * [p+f y corners])-6378000;
    first = inf;
    for m = 1:25
        first = min(first,minimum(p+q(:,m),sources));
        assert(min(n.' * (sources-(p+q(:,m))))>0 && n.'*(y-p-q(:,m))>0)
    end
    clearances = [minimum(y,sources) first minimum(y,p+q) frame lower];
    recorded = [rec.direct_m rec.incident_m rec.terminal_m rec.frame_m rec.support_m];
    out.geometry_error_m = max([out.geometry_error_m abs(clearances-recorded)]);
    out.min_clearance_m = min(out.min_clearance_m,clearances);
    sites(i) = struct('receiver',y,'corner',p,'axis',n,'shifts',q); %#ok<AGROW>
end
assert(min(out.min_clearance_m)>0 && out.geometry_error_m<1e-6)
assert(out.certificate_error<1e-8 && out.factor_error<1e-8 && out.pattern_error<1e-8)
end


function z = phasor(d)
z = exp(1i*(80*pi)*d);
end

function g = pattern(v,bore)
x = (80*pi)*norm(cross(direction(v),direction(bore)));
if x<1e-5
    g = 1-5*x*x/64;
else
    g = besselj(1,x)/(2*x)+36*besselj(3,x)/x^3;
end
assert(g>0)
end

function v = ground_pattern(ray,up)
v = atan2d(norm(cross(ray,up)),ray.'*up);
high = 20*log10(20)+8.4;
flat = -1+15*log10(20);
if v<sqrt(high-flat)
    db = high-v^2;
elseif v<4.75
    db = flat;
else
    assert(v<33.1)
    db = 29-25*log10(v);
end
v = 10^(db/10);
end

function h = response(ray,q)
h = phasor(norm(ray))*phasor(-q.'*direction(ray));
end

function x = rebuild(sites,s,shape)
G = position(0,100,36000000);
gt = position(0,100,0);
factor = (.025/(4*pi))^2/(1.380649e-23*235.3*1e8);
if s.single==0, lat=[-2.5 0 2.5]; else, lat=s.single; end
J = numel(lat);
N = prod(shape);
x.direct = zeros(N,6,J);
x.incident = zeros(N,25,6,J);
x.user = zeros(25,6);
x.geo_ris = zeros(25,6);
x.gt = zeros(N,N,J);
k = 10^(s.leo_db/10);
for i = 1:6
    y = sites(i).receiver;
    p = sites(i).corner;
    q = sites(i).shifts;
    n = sites(i).axis;
    u = direction(y-p);
    power_factor = @(ray) (u.'*n)*(n.'*direction(ray));
    x.user(:,i) = phasor(vecnorm((y-p)-q)).';
    x.geo_direct(i,1) = phasor(norm(G-y));
    x.geo_ris(:,i) = response(G-p,q);
    x.gd(i,1) = 1e7*factor*pattern(y-G,gt-G)/norm(y-G)^2;
    x.gr(i,1) = 1e6*factor*pattern(p-G,gt-G)*power_factor(G-p)/norm(p-G)^2;
    for j = 1:J
        sat = position(lat(j),100,550000);
        emit = offsets(-sat,[1;0;0],.25,shape(1),shape(2));
        dn = 1e3*factor/norm(y-sat)^2/(1+k);
        av = 1e2*factor*power_factor(sat-p)/norm(p-sat)^2/(1+k);
        x.sigma(j,i) = dn;
        x.tile(j,i) = av;
        x.direct(:,i,j) = sqrt(k*dn)*response(y-sat,emit);
        x.incident(:,:,i,j) = sqrt(k*av)*response(p-sat,emit)*phasor(-direction(sat-p).'*q);
        a = response(gt-sat,emit);
        level = 100*factor*ground_pattern(sat-gt,G-gt)/norm(gt-sat)^2;
        x.gt(:,:,j) = level*(eye(N)+k*a*a')/(1+k);
    end
end
end

function [err,slack,rateError] = evaluate(row,name,x,beta)
z = row.methods.(name);
s = row.settings;
[N,~,J] = size(x.direct);
fast = contains(name,'TTS');
ap = startsWith(name,'AP');
if endsWith(name,'NoRIS')
    ru = 0;
    phi = ones(25,6);
else
    ru = 10*.02^2;
    if endsWith(name,'PA')
        source = row.methods.AP_AO;
    else
        source = z;
    end
    phi = exp(1i*source.angles.');
end
assert(isequal(size(phi),[25 6]) && (z.certified~=strcmp(name,'AP_initial')))
c = 10^(s.ground_db/10);
rv = ru/(1+c);
r = sqrt(c*rv)*x.user.*phi;
% GEO and LEO see the same final leg. The GEO scatter still sees its
% own incidence angle. Both scatter contributions are in the denominator.
direct = x.geo_direct.*sqrt((1000/1001)*x.gd);
via = sum(x.geo_ris.*r,1).'.*sqrt((1000/1001)*x.gr);
offset = 1+abs(direct+via).^2+x.gd/1001 + ...
    25*x.gr*(ru+1000*rv)/1001;
t = z.t(:);
rho = z.rho(:);
p = reshape(z.coeff,J,6);
assert(min([t;rho;p(:)])>=0 && abs(sum(t)-1)<1e-8 && abs(sum(rho)-1)<1e-8)
lambda = t./offset;
power = zeros(J,1);
gt = 0;
signal = zeros(6,1);
total = zeros(6,1);
frac = 0;
for j = 1:J
    Q = zeros(N,N,6);
    H = zeros(N,6);
    fourth = zeros(6,1);
    T = x.gt(:,:,j);
    priced = rho(1)*T/s.limit + rho(1+j)*eye(N)/s.power;
    for i = 1:6
        A = x.incident(:,:,i,j);
        path = A*r(:,i);
        h = x.direct(:,i,j)+path;
        H(:,i) = h;
        av = x.tile(j,i);
        B = rv*A*A';
        v = x.sigma(j,i)+25*av*ru;
        Q(:,:,i) = h*h'+B+v*eye(N);
        priced = priced+lambda(i)*Q(:,:,i);
        if fast
            % Total variance of ||channel||^2 by conditioning on the
            % final path. This also retains the mean/direct cross term.
            meanB = real(trace(B));
            varB = norm(B,'fro')^2+2*real(h'*B*h);
            covar = av*rv*(meanB+2*real(h'*path));
            varV = av^2*25*rv^2*(1+2*c);
            average = norm(h)^2+meanB;
            spread = varB+2*(N+1)*covar+N*(N+1)*varV + 2*v*average+N*v^2;
            fourth(i) = (average+N*v)^2+spread;
        end
    end
    if ap
        beams = direction(priced\H);
    else
        beams = H;
    end
    for i = 1:6
        if fast
            C = Q(:,:,i);
            own = real(trace(C))^2;
        else
            C = beams(:,i)*beams(:,i)';
            own = abs(H(:,i)'*beams(:,i))^2;
        end
        watts = real(trace(C));
        leak = real(trace(T*C));
        rx = real(reshape(Q,N*N,6)'*C(:));
        if fast, rx(i)=fourth(i); end
        price = lambda.'*rx+rho(1)*leak/s.limit+rho(1+j)*watts/s.power;
        frac = max(frac,lambda(i)*own/price);
        signal(i) = signal(i)+p(j,i)*own;
        total = total+p(j,i)*rx;
        power(j) = power(j)+p(j,i)*watts;
        gt = gt+p(j,i)*leak;
    end
end
interference = total-signal;
assert(min(interference)>-1e-9 && frac>0 && frac<1)
levels = signal./(offset+interference);
padded = beta*signal./(offset+beta*interference);
assert(min(padded-beta*levels)>-1e-9 && max(padded-levels)<1e-9)
slack = [s.power-beta*max(power), s.limit-beta*gt];
rateError = abs(sum(log2(1+levels))-sum(log2(1+z.sinr(:))));
err = [max(abs(levels-z.sinr(:))), abs(min(levels)-z.value), ...
    abs(frac/(1-frac)-z.upper), max(abs(power-z.power(:))), abs(gt-z.gt), ...
    max(0,max(power)-s.power), max(0,gt-s.limit)];
end
