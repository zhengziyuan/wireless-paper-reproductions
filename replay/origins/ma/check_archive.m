function report = check_archive(root, keys, speed)
% Independent evaluation of the selected terminal arrays.
% Run check_archive from this directory with base MATLAB R2022b.
if nargin < 1 || isempty(root)
    root = fileparts(mfilename('fullpath'));
end
if nargin < 2 || isempty(keys)
    keys = {'p-6-30','p-100-30'};
end
if nargin < 3, speed = false; end
geo = loadFile(root, 'inputs', 'geometry');
z1 = loadFile(root, 'inputs', 'fields-00');
z2 = loadFile(root, 'inputs', 'fields-25');
assert(z1.first == 0 && z2.first == 25);
field = cat(1, complex(z1.real, z1.imag), complex(z2.real, z2.imag));
assert(isequal(size(field), [50,10,8,7]));
assert(isequal(size(geo.folded), [100,7,2]));
rows = cell(numel(keys),1);
for k = 1:numel(keys)
    if speed
        record = loadFile(root, 'refined', keys{k});
    else
        record = loadFile(root, 'results', keys{k});
    end
    assert(strcmp(record.key, keys{k}));
    rows{k} = verify(geo, field, record, speed);
end
report = struct('n',numel(keys),'refined',speed,'keys',{keys},'rows',{rows});
end

function x = loadFile(root,folder,key)
x = jsondecode(fileread(fullfile(root,folder,[key '.json'])));
end

function z = verify(geo, field, record, speed)
cfg = record.setup;
N = cfg.n;
M = cfg.m;
p = cfg.power;
K = cfg.kappa;
assert(N>M && M>=1 && p>0 && K>0);
fixed = zeros(N,2);
for i = 1:N
    fixed(i,:) = .5 * [mod(i-1,N/2)-(N/2-1)/2, floor((i-1)/(N/2))-.5];
end
bound = cfg.aperture*[N/4,1];
worst = zeros(1,7);
dmin = inf;
room = inf;
count = 0;
neg = 0;
for layout = 1:50
    u = reshape(geo.folded(layout,1:M,:),[M,2]);
    beta = reshape(geo.gain(layout,1:M),[1,M]);
    diffuse = reshape(field(layout,:,1:N,1:M),[10,N,M]);
    for method = {'MRT','ZF'}
        kind = method{1};
        v = record.(kind);
        t = reshape(v.positions(layout,:,:),[N,2]);
        room = min(room,min(bound-abs(t),[],'all'));
        for i = 2:N
            dist = sqrt(sum((t(1:i-1,:)-t(i,:)).^2,2));
            dmin = min(dmin,min(dist));
        end
        H = exp(2i*pi*(t*u.'));
        value = design(H,beta,K,p,kind);
        worst(1) = max(worst(1),abs(value-v.objective(layout)));
        [data, ~, err] = rates(H,beta,diffuse,K,p,kind);
        worst(2) = max(worst(2),abs(mean(data)-v.mean(layout)));
        worst(3:4) = max(worst(3:4),err);
        count = count+10;
    end
    if cfg.fixed && ~speed
        hf = exp(2i*pi*fixed*u.');
        [direct, ~, err] = rates(hf,beta,diffuse,K,p,'MRT');
        worst(3:4) = max(worst(3:4),err);
        [flat, cost, err] = rates(hf,beta,diffuse,K,p,'ZF');
        worst(3:4) = max(worst(3:4),err);
        raw = (p+sum(cost,2))/M-cost;
        neg = neg+sum(min(raw,[],2)<-1e-12);
        relaxed = sum(log2(1+raw./cost),2);
        feasible = zeros(10,1);
        for sample = 1:10
            lo = min(cost(sample,:));
            hi = lo+p;
            for steps = 1:65
                level = (lo+hi)/2;
                if sum(max(level-cost(sample,:),0)) > p
                    hi = level;
                else
                    lo = level;
                end
            end
            q = max(lo-cost(sample,:),0);
            assert(abs(sum(q)-p)<1e-10);
            feasible(sample) = sum(log2(1+q./cost(sample,:)));
        end
        a = record.fixed.mean;
        worst(5) = max([worst(5), abs(mean(direct)-a.matched_MRT(layout)), ...
                        abs(mean(flat)-a.matched_ZF(layout))]);
        worst(6) = max([worst(6), abs(mean(feasible)-a.ZF(layout)), ...
                        abs(mean(relaxed)-a.relaxed_ZF(layout))]);
        if isfield(record,'qt') && isfield(record.qt,'power')
            a = record.qt;
            P = reshape(a.power((layout-1)*10+(1:10),:),[10,M]);
            assert(min(P,[],'all')>=0 && max(sum(P,2))<=p+1e-10);
            alt = rates(hf,beta,diffuse,K,p,'MRT',P);
            worst(7) = max(worst(7),abs(mean(alt)-a.mean(layout)));
        end
    end
end
assert(count==1000);
if cfg.fixed && ~speed, assert(neg==record.fixed.negative); end
assert(dmin>=.5-1e-8 && room>=-1e-8 && all(worst<1e-7));
z = struct('key',record.key,'errors',worst,'count',count,'negative',neg,...
           'minimum_spacing',dmin,'minimum_margin',room);
end

function value = design(H,beta,k,p,method)
[N,M] = size(H);
total = 0;
for i = 1:M
    other = [1:i-1 i+1:M];
    if strcmp(method,'MRT')
        si = beta(i)^2*(N^2+(2*k+1)*N/(k+1)^2);
        denom = N*sum(beta)/p;
        for j = other
            denom = denom+beta(i)*beta(j)*((2*k+1)*N ...
                + k^2*abs(H(:,i)'*H(:,j))^2)/(k+1)^2;
        end
        ratio = si/denom;
    else
        % Inverse diagonal through the Schur complement of the other users.
        A = (eye(M)+k*(H'*H)/N)/(1+k);
        q = A(i,i);
        if M > 1
            q = q-A(i,other)*(A(other,other)\A(other,i));
        end
        ratio = real(q)*(N-M)*p*beta(i)/M;
    end
    total = total+log2(1+ratio);
end
value = total;
end

function [rate,cost,errors] = rates(H,beta,D,k,p,method,power)
[N,M] = size(H);
rate = zeros(10,1);
cost = zeros(10,M);
errors = [0,0];
for j = 1:10
    G = (H.*sqrt(beta*k)+reshape(D(j,:,:),[N,M]))/sqrt(k+1);
    if strcmp(method,'MRT')
        if nargin == 7
            W = G.*sqrt(power(j,:)./sum(abs(G).^2));
        else
            W = G*(sqrt(p)/norm(G,'fro'));
        end
    else
        W = zeros(N,M);
        for i = 1:M
            other = [1:i-1 i+1:M];
            h = G(:,i);
            if M > 1
                [Q,~] = qr(G(:,other),0);
                h = h-Q*(Q'*h);
            end
            W(:,i) = h*(sqrt(p/M)/norm(h));
            cost(j,i) = 1/abs((h'/norm(h))*G(:,i))^2;
        end
    end
    Y = abs(G'*W).^2;
    b = diag(Y);
    Y(1:M+1:end) = 0;
    rate(j) = sum(log2(1+b./(1+sum(Y,2))));
    if nargin < 7
        errors(1) = max(errors(1),abs(norm(W,'fro')^2-p));
    end
    if strcmp(method,'ZF')
        errors(2) = max(errors(2),max(Y,[],'all'));
    end
end
end
