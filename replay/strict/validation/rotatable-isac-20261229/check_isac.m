function result=check_isac()
% MATLAB evaluation of every available terminal design, regardless of stop.
root=fileparts(mfilename('fullpath'));
data=jsondecode(fileread(fullfile(root,'endpoints.json')));
packet=jsondecode(fileread(fullfile(root,'trials.json')));
assert(numel(data.slots)==30);
errors=zeros(1,6); values=zeros(27,3); n=0;
for i=1:numel(data.slots)
    a=data.slots(i);
    keys=fieldnames(a);
    key=keys(endsWith(keys,'case','IgnoreCase',true));
    assert(isscalar(key));
    label=a.(key{1});
    c=data.scenes.(matlab.lang.makeValidName(label));
    if ~a.returned
        assert(isempty(a.state)); continue
    end
    n=n+1;
    s=a.state;
    [W,t,r]=unpack(s);
    bound=(pi/2)*[repmat(startsWith(a.scheme,'Rot-BS'),3,1);repmat(endsWith(a.scheme,'Rot-RIS'),3,1)];
    assert(max(abs(r)-bound)<=1e-7 && max(abs(abs(t)-1))<=1e-7 && norm(W,'fro')^2<=c.power+1e-7);
    [h,G,b]=paths(c,r);
    if contains(a.scheme,'No-RIS'), b(:)=0; end
    v=fields(c,h+b*(t.*G),W,[]);
    names={'utility','rate','nmse','iota','pattern','sinr'};
    for j=1:numel(names)
        actual=s.(names{j}); expected=v.(names{j});
        errors(j)=max(errors(j),max(abs(expected(:)-actual(:))./max(1,abs(actual(:)))));
    end
    values(n,:)=[v.utility,v.rate,v.nmse];
end
assert(n==27 && max(errors)<1e-7);
% Check all fixed trial geometries. At these scales a binary64 difference
% of absolute objectives cannot be used as a precise Armijo test.
armijo=zeros(2,1); reference=zeros(2,1); peak=zeros(2,1);
for kind=1:2
    if kind==1
        a=packet.rotation; c=data.scenes.x014;
    else
        a=packet.phase; c=data.scenes.x045;
    end
    [W,t,r]=unpack(a.state);
    [h,G,b]=paths(c,r);
    base=fields(c,h+b*(t.*G),W,a.iota);
    for j=1:numel(a.trials)
        trial=a.trials(j);
        if kind==1
            [H,A,B]=paths(c,trial.r(:));
            F=H+B*(t.*A);
            increment=trial.gradient_dot_delta;
        else
            u=complex(trial.theta.re(:),trial.theta.im(:));
            F=h+b*(u.*G);
            increment=trial.alpha*a.slope;
        end
        val=fields(c,F,W,a.iota);
        gap=str2double(trial.mp100);
        peak(kind)=max(peak(kind),abs((val.utility-base.utility)-gap));
        required=a.control.armijo*increment;
        armijo(kind)=armijo(kind)+trial.old_accept;
        reference(kind)=reference(kind)+(gap>=required);
        assert((gap>=required)==trial.reference_accept);
    end
end
assert(all(peak<1e-7) && isequal(armijo,[1;0]) && isequal(reference,[15;69]));
result=struct('runtime',version,'available',n,'missing',30-n,'max_scaled_errors',errors,...
    'utility_rate_nmse',values,'max_increment_roundoff',peak,'historical_accepts',armijo,...
    'accepts_from_retained_precision',reference,'fresh_solved',0,'paper_pass',false);
end

function [W,t,r]=unpack(s)
W=complex(s.w_re,s.w_im);
t=complex(s.theta_re(:),s.theta_im(:));
r=s.rotation(:);
end

function out=fields(c,F,W,amp)
k=numel(c.noise);
P=abs(F'*W).^2;
Y=P(1:k,:);
sig=diag(Y);
for j=1:k, Y(j,j)=0; end
rat=sig./(sum(Y,2)+c.noise(:));
R=sum(log1p(rat))/log(2);
p=sum(P(k+1:end,:),2);
d=c.desired_pattern(:);
if isempty(amp)
    assert((p'*d)>c.iota_denominator_epsilon);
    amp=(p'*p)/(p'*d);
end
loss=(norm(p/amp-d)/norm(d))^2;
out=struct('iota',amp,'nmse',loss,'utility',R-c.rho*loss,'rate',R,'pattern',p,'sinr',rat);
end

function [h,g,B]=paths(c,r)
a=@(d) array_vec(c,c.bs_coordinates,c.bs_center,r(1:3),d);
b=@(d) array_vec(c,c.ris_coordinates,c.ris_center,r(4:6),d);
k=numel(c.noise);
qn=numel(c.desired_pattern);
m=size(c.bs_coordinates,1); n=size(c.ris_coordinates,1);
h=zeros(m,k+qn); g=zeros(n,k+qn); B=zeros(m,n);
for p=1:c.paths_per_link
    for j=1:k
        h(:,j)=h(:,j)+complex(c.bu_gain_re(j,p),c.bu_gain_im(j,p))*a(c.bu_directions(j,p,:));
        g(:,j)=g(:,j)+complex(c.ru_gain_re(j,p),c.ru_gain_im(j,p))*b(c.ru_directions(j,p,:));
    end
    B=B+complex(c.br_gain_re(p),c.br_gain_im(p))*a(c.br_directions(p,:))*b(c.rb_directions(p,:))';
end
for j=1:qn
    h(:,k+j)=a(c.bt_directions(j,:));
    g(:,k+j)=b(c.rt_directions(j,:));
end
end

function v=array_vec(c,locations,center,r,d)
R=eye(3);
for j=1:3
    Q=eye(3); pair=1+mod([j,j+1],3);
    Q(pair,pair)=[cos(r(j)) -sin(r(j));sin(r(j)) cos(r(j))];
    R=R*Q;
end
direction=R'*d(:);
gain=c.maximum_gain*(direction(3)>0)*max(direction(3),0)^c.directivity_exponent;
v=sqrt(gain)*exp(2i*pi/c.wavelength*(locations*direction+center(:)'*d(:)));
end
