function out = check_exact(group,root)
%CHECK_EXACT Replay each new full-distance design with base MATLAB.
%   check_exact('multi') checks 120 settings and 960 endpoints.
%   check_exact('single') checks 96 settings and 192 endpoints.
%   check_exact('matched') checks 120 matched settings before and after
%   the second pricing pass, using the family files from pool/matched.
%   check_exact('physical','M045') constructs an unweighted link model
%   from the parameter grid alone (fields L, s, rows and geometry checks).
%   For 'single' or 'multi', root contains states/group-*.json. No figures, stored
%   wavefronts or previous fits are inputs. The only helper is six_links.
%   The seven maxima use the order in check_wave. Resource margins are
%   budget minus measured use. The GT budget is in receiver-noise units.
if nargin < 1, group = 'multi'; end
group = char(group);
assert(any(strcmp(group,{'multi','single','matched','physical'})),'Choose multi, single, matched or physical')
here = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(root), root = here; end
saved = path;
cleanup = onCleanup(@()path(saved)); %#ok<NASGU>
addpath(fileparts(here),'-begin')
if strcmp(group,'physical')
    assert(nargin==2 && ~isempty(regexp(char(root),'^[MS][0-9]{3}$','once')))
    tag=char(root);
    grid=plan(tag(1)=='S');
    point=grid(1+str2double(tag(2:4)),:);
    s=struct('leo_db',point(1),'ground_db',point(2),'limit',point(3),...
             'power',point(4),'cells',point(5),'single',point(6),'signed',true);
    if s.single~=0 && point(7)==4, s.antenna_rows=4; end
    [L,check]=build(s,point(7));
    out=struct('L',L,'s',s,'rows',point(7),'geometry',check);
    return
end
if strcmp(group,'matched')
    if nargin < 2 || isempty(root) || strcmp(root,here), root=fullfile(here,'pool','matched'); end
    out = check_families(root);
    return
end
isSingle = strcmp(group,'single');
grid = plan(isSingle);
methods = {'AP_NoRIS','MR_S_NoRIS','MR_TTS_NoRIS','AP_AO',...
           'MR_S_PA','MR_TTS_PA','MR_S_TS','MR_TTS_TS'};
if isSingle, methods = methods([4 8]); end
count = size(grid,1);
assert(count == 120-24*isSingle)
K = numel(methods);
endpoints = count*K;
seen = false(count,1);
geometry = zeros(count,10);
errors = zeros(endpoints,10);
slack = zeros(endpoints,4);
diag = zeros(endpoints,6);
paths = dir(fullfile(root,'states',[group '-*.json']));
assert(~isempty(paths),'No exact-state files in this group')
for f = 1:numel(paths)
    rows = jsondecode(fileread(fullfile(paths(f).folder,paths(f).name)));
    for k = 1:numel(rows)
        if iscell(rows), row = rows{k}; else, row = rows(k); end
        idx = row.id+1;
        assert(isscalar(idx) && idx == fix(idx) && idx >= 1 && idx <= count && ~seen(idx),...
               'Repeated or invalid configuration ID')
        s = row.settings;
        assert(strcmp(row.profile,'exact') && s.signed && (s.single ~= 0) == isSingle)
        assert(isequal(sort(fieldnames(row.methods)),sort(methods(:))),...
               'Missing or unexpected beam policy')
        n = 4;
        if isfield(s,'antenna_rows')
            assert(isSingle && s.antenna_rows == 4)
        elseif isSingle
            n = 6;
        end
        point = [s.leo_db s.ground_db s.limit s.power s.cells s.single n];
        assert(all(abs(point-grid(idx,:)) <= 2e-13*max(1,abs(grid(idx,:)))),...
               'Physical setting mismatch for %s %d',group,row.id)
        seen(idx) = true;
        [links,check] = build(s,n);
        geometry(idx,:) = check;
        for h = 1:K
            slot = (idx-1)*K+h;
            [e,b,d] = endpoint(s,links,row.methods,methods{h});
            assert(all(isfinite([e b d])),'Nonfinite endpoint %d %s',row.id,methods{h})
            errors(slot,:) = e;
            slack(slot,:) = b;
            diag(slot,:) = d;
        end
    end
end
assert(all(seen),'Incomplete exact grid')
out = metrics(errors,slack,diag);
out.profile = 'exact';
out.group = group;
out.cases = count;
out.endpoints = endpoints;
out.user_sinrs = 6*endpoints;
out.error_order = {'sinr','minimum','upper','power_W','gt','power_excess_W','gt_excess'};
out.methods = strrep(methods,'_','-');
[~,worst] = max(errors(:,1:7),[],1);
out.worst_id = floor((worst-1)/K);
out.worst_method = out.methods(mod(worst-1,K)+1);
for h = 1:K
    subset = h:K:endpoints;
    out.by_method.(methods{h}) = metrics(errors(subset,:),slack(subset,:),diag(subset,:));
end
assert(all(isfinite(geometry),'all'))
out.orientation_error = max(geometry(:,1));
out.reference_phase_error = max(geometry(:,2));
out.distance_identity_error_m = max(geometry(:,3));
out.increment_identity_error_m = max(geometry(:,4));
out.curvature_order = {'LEO_user','LEO_GT','LEO_RIS','GEO_RIS','RIS_user'};
out.max_excess_by_link_m = max(geometry(:,5:9),[],1);
out.max_excess_rad = 2*pi/.025*out.max_excess_by_link_m;
out.min_incident_cosine = min(geometry(:,10));
% The direction test removes a common reference rotation. Even one ULP at
% GEO range can affect the absolute phase. Report the latter separately.
assert(out.orientation_error < 1e-6 && out.reference_phase_error < 1e-5,...
       'Array and reference phasor differences %.12g, %.12g',out.orientation_error,out.reference_phase_error)
assert(out.distance_identity_error_m < 4e-8 && out.increment_identity_error_m < 1e-11)
assert(out.min_incident_cosine > 0)
assert(max(out.maxima) < 5e-4 && out.max_gap_error < 5e-5,...
       'Endpoint discrepancies %s, IDs %s, gap error %.12g',...
       mat2str(out.maxima,9),mat2str(out.worst_id),out.max_gap_error)
assert(out.max_power_excess_W < 1e-4 && out.max_gt_excess < 1e-7,...
       'Power excess %.12g W at %d, GT excess %.12g at %d',...
       out.max_power_excess_W,out.worst_id(6),out.max_gt_excess,out.worst_id(7))
assert(out.max_fourth_relative_error < 1e-10 && out.max_rayleigh_error < 1e-8)
end

function data = metrics(E,S,D)
% E contains absolute deviations. S retains signed physical slack, including
% roundoff-sized negative amounts. Do not silently rescale stored powers.
data.endpoints = size(E,1);
data.maxima = max(E(:,1:7),[],1);
data.max_gap_error = max(E(:,8));
data.max_fourth_relative_error = max(E(:,9));
data.max_rayleigh_error = max(E(:,10));
data.min_power_margin_W = min(S(:,1));
data.min_gt_margin = min(S(:,2));
data.min_price_margin = min(S(:,3));
data.min_gap_margin = min(S(:,4));
data.max_power_excess_W = data.maxima(6);
data.max_gt_excess = data.maxima(7);
data.max_price_deficit = max(0,-data.min_price_margin);
data.max_gap_excess = max(0,-data.min_gap_margin);
data.min_sinr = min(D(:,1));
data.min_denominator = min(D(:,2));
data.max_power_fraction = max(D(:,3));
data.max_gt_fraction = max(D(:,4));
data.min_recomputed_gap = min(D(:,5));
data.max_recomputed_gap = max(D(:,5));
data.max_simplex_error = max(D(:,6));
data.outside_python_power_tol = nnz(S(:,1) < -1e-7);
data.outside_python_gt_tol = nnz(S(:,2) < -1e-8);
data.outside_python_gap_tol = nnz(D(:,5) < -1e-8 | D(:,5) > 2.1e-7);
end

function grid = plan(single)
% Independent reconstruction of unique settings in first-appearance order.
% Columns are K_LEO,dB, K_RU,dB, GT limit, W per LEO, cells, latitude, rows.
grid = zeros(0,7);
if single
    for k = [0 20]
        for v = 1:12
            for lat = [1.25 2.5]
                for n = [6 4]
                    grid(end+1,:) = [k 10 v/100 150 25 lat n]; %#ok<AGROW>
                end
            end
        end
    end
    return
end
for k = [20 0]
    for dbw = 0:(15+3*(k==0))
        grid(end+1,:) = [k k .06 10^(dbw/10) 25 0 4]; %#ok<AGROW>
    end
end
for k = [20 0]
    for v = 1:12
        grid(end+1,:) = [k 10 v/100 50 25 0 4]; %#ok<AGROW>
    end
    for m = 5:5:45
        grid(end+1,:) = [k 10 .06 50 m 0 4]; %#ok<AGROW>
    end
end
for k = [0 10 20]
    for g = -12:3:30
        grid(end+1,:) = [k g .06 50 25 0 4]; %#ok<AGROW>
    end
end
grid = unique(grid,'rows','stable');
end

function [L,check] = build(s,rows)
% Keep only the reference gains. Compare tangent orientations to the
% independent signed steering helper, never use the helper's fields as U.
baseline = six_links(s);
L.nn = baseline.nn;
L.nr = baseline.nr;
L.ng = baseline.ng;
L.gn = baseline.gn;
L.gr_gain = baseline.gr_gain;
if s.single == 0, sat = [-2.5 0 2.5]; else, sat = s.single; end
J = numel(sat);
N = size(baseline.d,3);
M = s.cells;
assert(N == 48/J)
L.d = complex(zeros(N,6,J));
L.T = complex(zeros(N,J));
L.U = complex(zeros(N,M,6,J));
L.r = complex(zeros(6,M));
L.gd = complex(zeros(6,1));
L.gr = complex(zeros(6,M));
lat = [-2 -2 0 0 2 2];
lon = [102 100 100 102 102 100];
geo = cart(0,100,36000000);
gt = cart(0,100,0);
leo = zeros(3,J);
tx = zeros(3,N,J);
check = [zeros(1,9) 1];
for j = 1:J
    a = cart(sat(j),100,550000);
    leo(:,j) = a;
    tx(:,:,j) = grid_offsets(-a,[1;0;0],rows,N/rows,.25);
    [z,u,c] = rays(gt-a,-tx(:,:,j));
    L.T(:,j) = z.';
    check = register(check,c,2);
    check(1) = max(check(1),relative_error(u,baseline.t(j,:)));
    check(2) = max(check(2),abs(z(1)-baseline.t(j,1)));
end
for i = 1:6
    user = cart(lat(i),lon(i),0);
    panel = cart(lat(i),lon(i)+.001,0);
    normal = unit(user-panel);
    surface = grid_offsets(normal,[0;0;1],5,M/5,1);
    [z,u,c] = rays(user-panel,-surface);
    L.r(i,:) = z;
    check = register(check,c,5);
    check(1) = max(check(1),max(abs(u-1)));
    check(2) = max(check(2),abs(z(1)-baseline.r(i,1)));
    L.gd(i) = rotation(norm(user-geo));
    check(2) = max(check(2),abs(L.gd(i)-conj(baseline.gd(i))));
    [z,u,c] = rays(panel-geo,surface);
    L.gr(i,:) = z;
    check = register(check,c,4);
    check(1) = max(check(1),relative_error(u,conj(baseline.gr(i,:))));
    check(2) = max(check(2),abs(z(1)-conj(baseline.gr(i,1))));
    check(10) = min(check(10),normal.'*unit(geo-panel));
    for j = 1:J
        a = leo(:,j);
        [z,u,c] = rays(user-a,-tx(:,:,j));
        L.d(:,i,j) = z.';
        check = register(check,c,1);
        check(1) = max(check(1),relative_error(u,baseline.d(j,i,:)));
        check(2) = max(check(2),abs(z(1)-baseline.d(j,i,1)));
        % delta(:,n,m) = q_m - p_n. Each of the N*M distances has its
        % own curvature correction and one common first-element reference.
        delta = reshape(surface,3,1,M)-reshape(tx(:,:,j),3,N,1);
        [z,u,c] = rays(panel-a,reshape(delta,3,N*M));
        L.U(:,:,i,j) = reshape(z,N,M);
        check = register(check,c,3);
        tangent = reshape(u,N,M);
        check(1) = max([check(1),relative_error(tangent(:,1),baseline.a(j,i,:)), ...
                        relative_error(tangent(1,:),conj(baseline.b(j,i,:)))]);
        check(2) = max(check(2),abs(z(1)-baseline.a(j,i,1)));
        check(10) = min(check(10),normal.'*unit(a-panel));
    end
end
end

function [wave,first,c] = rays(ray,delta)
% Use the difference of squared lengths divided by the SUM of lengths.
% In particular no subtraction of two GEO ranges enters the phase.
D = norm(ray);
dist = sqrt(sum((ray+delta).^2,1));
dot_product = ray.'*delta;
change = (2*dot_product+sum(delta.^2,1))./(dist+D);
linear = dot_product/D;
perp = delta-(ray/D)*linear;
extra = sum(perp.^2,1)./(dist+D+linear);
c = [max(abs((D+change)-dist)),max(abs(change-(linear+extra))),max(extra)];
wave = rotation(D).*rotation(change);
first = rotation(linear);
end

function check = register(check,c,k)
check(3:4) = max(check(3:4),c(1:2));
check(4+k) = max(check(4+k),c(3));
end

function gap = relative_error(steering,other)
% Ignore a common path rotation when testing the array axes.
gap = max(abs(steering(:)-other(:)/other(1)));
end

function p = cart(lat,lon,height)
% The reference length is the double-precision Cartesian range, without
% rounding the range or reducing coordinates modulo the wavelength.
rad = [lat lon]/180*pi;
p = (6378000+height)*[cos(rad(1))*cos(rad(2));cos(rad(1))*sin(rad(2));sin(rad(1))];
end

function v = unit(v)
v = v/norm(v);
end

function z = rotation(metres)
% Field convention y = h^H w, carrier wavelength 0.025 m.
z = exp(1i*((2*pi*metres)/.025));
end

function xyz = grid_offsets(normal,seed,n,m,pitch)
normal = unit(normal);
horizontal = unit(seed-normal*(normal.'*seed));
vertical = cross(normal,horizontal);
index = 0:n*m-1;
xyz = pitch*(horizontal*floor(index/m)+vertical*mod(index,m));
end

function [err,margin,details] = endpoint(s,L,methods,name)
rec = methods.(name);
[N,J] = size(L.T);
M = s.cells;
K = 10^(s.leo_db/10);
A = 10^(s.ground_db/10);
ap = startsWith(name,'AP_');
tts = contains(name,'TTS');
if endsWith(name,'NoRIS')
    rv = 0;
    phi = ones(6,M);
else
    rv = .004/(1+A);
    if endsWith(name,'_PA')
        % The power-only MR comparison inherits the AP phase commands.
        theta = methods.AP_AO.angles;
    else
        theta = rec.angles;
    end
    assert(isequal(size(theta),[6 M]) && all(isfinite(theta),'all'))
    phi = exp(1i*theta);
end
assert(max(abs(abs(phi)-1),[],'all') < 1e-12)
coef = reshape(rec.coeff,J,6);
rho = rec.rho(:);
t = rec.t(:);
assert(numel(rho) == J+1 && numel(t) == 6 && numel(rec.sinr) == 6 && numel(rec.power) == J)
assert(all(isfinite([t;rho;coef(:)])) && min([t;rho;coef(:)]) >= 0)
simplex = max(abs([sum(t) sum(rho)]-1));
assert(simplex < 1e-8 && rec.certified && rec.gap >= -1e-9 && rec.gap <= 2e-7)
assert(abs((rec.upper-rec.value)/max(1,rec.upper)-rec.gap) < 1e-9)
r = sqrt(A*rv)*L.r.*phi;
geo = sqrt(1000/1001*L.gr_gain).*L.gr;
g = sqrt(1000/1001*L.gn).*L.gd+sum(geo.*r,2);
% GEO contribution combines coherent fields first, then adds the two
% diffuse terms of the product channel and the direct diffuse component.
r2 = sum(abs(r).^2,2);
diffuse = L.gn/1001+L.gr_gain/1001.*(r2+M*rv)+rv*sum(abs(geo).^2,2);
noise = 1+diffuse+abs(g).^2;
lambda = t./noise;
denominator = noise;
useful = zeros(6,1);
watts = zeros(J,1);
leak = 0;
fraction = 0;
moment_error = 0;
rayleigh_error = 0;
I = eye(N);
for j = 1:J
    gt = sqrt(K*L.ng(j)/(1+K))*L.T(:,j);
    Psi = gt*gt'+L.ng(j)/(1+K)*I;
    R = rho(1)/s.limit*Psi+rho(j+1)/s.power*I;
    Q = complex(zeros(N,N,6));
    C = complex(zeros(N,N,6));
    H = complex(zeros(N,6));
    fourth = zeros(6,1);
    variance = zeros(6,1);
    for i = 1:6
        dv = L.nn(j,i)/(1+K);
        av = L.nr(j,i)/(1+K);
        U = sqrt(K*av)*L.U(:,:,i,j);
        via = U*r(i,:).';
        h = sqrt(K*dv)*L.d(:,i,j)+via;
        H(:,i) = h;
        B = rv*(U*U');
        f = dv+av*(r2(i)+M*rv);
        C(:,:,i) = B+f*I;
        Q(:,:,i) = h*h'+C(:,:,i);
        R = R+lambda(i)*Q(:,:,i);
        if tts
            % Condition on the random final hop. The conditional variance
            % depends on that hop, so its covariance with signal power is
            % required. tr(B^2) is the squared Frobenius norm for Hermitian B.
            trB = real(trace(B));
            q = real(h'*h)+trB;
            q2 = q^2+norm(B,'fro')^2+2*real(h'*B*h);
            joint = av*rv*(trB+2*real(h'*via));
            varf = av^2*rv*(2*r2(i)+M*rv);
            fourth(i) = q2+2*(N+1)*(q*f+joint)+N*(N+1)*(f^2+varf);
            % Independently evaluate self interference without cancellation.
            V = C(:,:,i);
            variance(i) = 2*real(h'*V*h)+norm(V,'fro')^2+...
                          2*(N+1)*joint+N*(N+1)*varf;
            assert(variance(i) > 0)
            equivalent = real(trace(Q(:,:,i)))^2+variance(i);
            moment_error = max(moment_error,abs(fourth(i)-equivalent)/max(equivalent,realmin));
        end
    end
    if ap
        % Each AP direction maximizes a generalized Rayleigh quotient at
        % these prices. Solve even for a stream allocated zero transmit power.
        Z = chol((R+R')/2,'lower');
        X = Z\H;
        W = Z'\X;
        W = W./vecnorm(W);
        dual = lambda.*sum(abs(X).^2,1).';
        fraction = max(fraction,max(dual));
    else
        W = H;
    end
    for k = 1:6
        if tts
            G = Q(:,:,k);
            wanted = real(trace(G))^2;
            own = variance(k);
        else
            w = W(:,k);
            G = w*w';
            wanted = abs(H(:,k)'*w)^2;
            own = real(w'*C(:,:,k)*w);
        end
        tx = real(trace(G));
        stopband = real(sum(conj(Psi).*G,'all'));
        received = real(reshape(Q,N*N,6)'*G(:));
        if tts, received(k) = fourth(k); end
        cost = lambda.'*received+rho(1)*stopband/s.limit+rho(j+1)*tx/s.power;
        assert(tx > 0 && stopband >= 0 && min(received) >= 0 && cost > 0 && own >= 0)
        ratio = lambda(k)*wanted/cost;
        if ap, rayleigh_error = max(rayleigh_error,abs(ratio-dual(k))); end
        fraction = max(fraction,ratio);
        received(k) = own;
        denominator = denominator+coef(j,k)*received;
        useful(k) = useful(k)+coef(j,k)*wanted;
        watts(j) = watts(j)+coef(j,k)*tx;
        leak = leak+coef(j,k)*stopband;
    end
end
assert(fraction > 0 && fraction < 1 && min(denominator) > 0 && min(useful) > 0)
sinr = useful./denominator;
lower = min(sinr);
upper = fraction/(1-fraction);
gap = (upper-lower)/max(1,upper);
margin = [s.power-max(watts),s.limit-leak,upper-lower,2e-7-gap];
err = [max(abs(sinr-rec.sinr(:))),abs(lower-rec.value),abs(upper-rec.upper),...
       max(abs(watts-rec.power(:))),abs(leak-rec.gt),max(0,-margin(1)),max(0,-margin(2)),...
       abs(gap-rec.gap),moment_error,rayleigh_error];
details = [lower,min(denominator),max(watts)/s.power,leak/s.limit,gap,simplex];
end

function out = check_families(root)
% The source solver writes all 12 thresholds of one architecture to a
% single file. Validate the entire geometry, including orientation and
% ordering, before decoding both reported points for each design.
errors=zeros(480,10);
slack=zeros(480,4);
diag=zeros(480,6);
slot=0;
coverage=false(10,12);
names={'AP_AO','MR_TTS_TS'};
for j=0:9
    x=jsondecode(fileread(fullfile(root,sprintf('family-%02d.json',j))));
    assert(x.id==j && x.attempts==150 && numel(x.points)==24 && numel(x.cases)==12)
    if j<2
        expected=(20-20*j);
        lat=0; n=4; pw=50;
    else
        expected=20*floor((j-2)/4);
        lat=1.25+1.25*floor(mod(j-2,4)/2);
        n=6-2*mod(j-2,2); pw=150;
    end
    for h=1:12
        if iscell(x.settings), s=x.settings{h}; else, s=x.settings(h); end
        assert(s.signed && s.leo_db==expected && s.ground_db==10 && s.cells==25)
        assert(s.single==lat && s.power==pw && abs(s.limit-h/100)<1e-13)
        if isfield(s,'antenna_rows')
            assert(n==4 && s.antenna_rows==n && lat>0)
        else
            assert(n==6 || lat==0)
        end
        [links,geo]=build(s,n);
        assert(max(geo(1:2))<1e-5 && geo(3)<4e-8 && geo(4)<1e-11 && geo(10)>0)
        coverage(j+1,h)=true;
        for m=1:2
            u=(h-1)*2+m;
            if iscell(x.points), p=x.points{u}; else, p=x.points(u); end
            name=names{m};
            key=matlab.lang.makeValidName('case');
            if isfield(p,'case'), key='case'; end
            assert(strcmp(strrep(p.method,'-','_'),name) && strcmp(p.(key),x.cases{h}))
            assert(numel(p.design.first)==180 && numel(p.final)==72)
            for phase=1:2
                if phase==1, r=p.design.endpoint; else, r=p.endpoint; end
                group=struct(); group.(name)=r;
                slot=slot+1;
                [e,b,d]=endpoint(s,links,group,name);
                assert(all(isfinite([e b d])),'Nonfinite family endpoint')
                errors(slot,:)=e;
                slack(slot,:)=b;
                diag(slot,:)=d;
            end
        end
    end
end
assert(all(coverage,'all') && slot==480)
out=metrics(errors,slack,diag);
out.cases=120;
out.users=6*slot;
assert(max(out.maxima)<1e-6 && out.max_gap_error<1e-6)
assert(out.max_power_excess_W<1e-7 && out.max_gt_excess<1e-8)
assert(out.max_fourth_relative_error<1e-10 && out.max_rayleigh_error<1e-8)
end

