function out=check_pitch(folder,bounds,layouts)
%CHECK_PITCH Case 13, direct Cartesian reconstruction at every tested spacing.
if nargin<1 || isempty(folder),folder=fileparts(mfilename('fullpath'));end
if nargin<2 || isempty(bounds),bounds=folder;end
if nargin<3 || isempty(layouts),layouts=folder;end
root=fileparts(fileparts(mfilename('fullpath')));
old=path;cleanup=onCleanup(@()path(old));
addpath(root,'-begin')
data=jsondecode(fileread(fullfile(root,'instant-inputs.json')));
geom=one(data.layouts,7);
[H,G,B,~,cfg,L]=channel_bank('physical-4b',1,0:999);
assert(isequal([cfg.U cfg.M cfg.ratio cfg.watts],[1 25 100 100]))
% Only the inter-feed pitch changes. Recover the unit diffuse draws from
% the nominal response. The real voltage pattern is positive in this scene.
means=L.mean;
sc=sqrt(L.variance);
X=([H;G]-means)./sc;
tab=readtable(fullfile(folder,'pitch.csv'));
axis=(100:25:1000)';
assert(isequal(tab.mm,axis) && all(tab.wavelengths==axis/25))
lower=zeros(size(axis));g=lower;d=g;err=g;
peak=zeros(1,7);choices=[];draws=0;stops=0;
target=10^0.3;
for j=1:numel(axis)
    mm=axis(j);
    v=jsondecode(fileread(fullfile(bounds,sprintf('bound-%04d.json',mm))));
    a=v.witness;
    assert(a.watts==100 && mm==v.mm)
    [m,u]=medium(geom,mm);
    if mm==200
        assert(max(abs(m-means),[],'all')<1e-11 && max(abs(u-L.variance),[],'all')<1e-11)
    end
    h=m(1:15,:);b=u(1:15,:);
    V=complex(a.V.real,a.V.imag);
    p=a.prices(:);q=a.shares(:);
    assert(all([p;q]>0) && max(abs(vecnorm(V)-1))<1e-12)
    assert(abs(sum(p)-1)+abs(sum(q)-1)<2e-12)
    W=V.*sqrt(100*q.');
    rg=ratios(abs(h*W).^2+b*abs(W).^2);
    S=h'*(p.*h)+diag(p.'*b)+eye(16)/100;
    f=zeros(15,1);
    for i=1:15
        T=p(i)*(h(i,:)'*h(i,:)+diag(b(i,:)));
        f(i)=max(real(eig((T+T')/2,(S+S')/2,'chol')));
    end
    cap=max(f)/(1-max(f));
    lower(j)=a.lower;
    g(j)=min(rg)-a.lower;
    d(j)=a.upper-cap;
    err(j)=max(abs([rg-a.lower;cap-a.lower]));
    assert(g(j)>0 && d(j)>0 && cap>min(rg)-1e-9 && a.upper-a.lower<1e-7)
    assert((a.lower>target && cap>=target) || (a.upper<target && cap<target))
    assert(tab.admit(j)==(a.lower>target))
    assert(abs(tab.lower_db(j)-10*log10(a.lower))<1e-8)
    dest=fullfile(layouts,sprintf('layout-%04d.json',mm));
    if ~isfile(dest),continue,end
    choices(end+1)=mm; %#ok<AGROW>
    data=jsondecode(fileread(dest));
    assert(data.mm==mm && data.K==15 && data.U==1 && data.starts==50 && a.lower>target)
    wave=m+sqrt(u).*X;
    for tag={'NoRIS','TwoStage','AO'}
        z=data.designs.(tag{1});
        w=complex(z.W.real,z.W.imag);
        phase=complex(z.phase.real,z.phase.imag);
        dose=abs(m(1:16,:)*w).^2+u(1:16,:)*abs(w).^2;
        channels=wave(1:16,:,:);
        if ~strcmp(tag{1},'NoRIS')
            r=L.ground.*phase(:).';
            A=m(17:end,:)*w;
            dose(16,:)=abs(m(16,:)*w+r*A).^2+u(16,:)*abs(w).^2+ ...
              L.diffuse*sum(abs(A).^2,1)+(abs(r).^2+L.diffuse)*(u(17:end,:)*abs(w).^2);
            channels(16,:,:)=channels(16,:,:)+pagemtimes(B.*phase(:).',wave(17:end,:,:));
        end
        stat=ratios(dose);
        raw=ratios(abs(pagemtimes(channels,w)).^2);
        actual=log2(1+raw);
        e=[abs(sum(abs(w).^2,'all')-100),max(abs(abs(phase)-1)),max(abs(stat-z.sinr(:))), ...
          abs(log2(1+stat(16))-z.score),max(abs(actual(16,:).'-z.mc.samples(:))), ...
          max(abs(mean(actual,2)-z.mc.users(:))), ...
          max(abs(mean(raw(1:15,:)<target,2)-z.mc.outage(:)))];
        assert(min(stat(1:15))>=target-1e-7)
        peak=max(peak,e);
        scores=zeros(1,50);
        for a0=1:50
            t=one(z.trials,a0);
            s=(t.active_gap<=1e-5 && t.phase_norm<=1e-6);
            if strcmp(tag{1},'AO'),s=s && ~isempty(t.change) && t.change<1e-4;end
            assert(s==t.stopped && t.seed==a0-1 && t.protection_margin>=-1e-8)
            scores(a0)=t.score;
            stops=stops+s;
        end
        assert(abs(max(scores)-z.score)<1e-10 && abs(scores(z.index+1)-z.score)<1e-10)
        draws=draws+numel(actual(16,:));
    end
end
ii=find(axis>=500 & axis<1000);
[best,j]=max(min([lower(ii-1),lower(ii),lower(ii+1)],[],2));
expected=500;
if best>target,expected(end+1)=axis(ii(j));end
expected=unique(expected(ismember(expected,axis(lower>target))));
assert(isequal(choices(:),expected(:)))
assert(max(err)<1e-7 && max(peak)<1e-7)
out=struct('pitches',numel(axis),'admitted',sum(lower>target),'chosen',choices, ...
    'draws',draws,'max_errors',peak,'stopped',stops,'max_width_error',max(err), ...
    'primal_margin',min(g),'dual_margin',min(d));
end

function [m,u]=medium(geom,mm)
x=geom.pos_array;
if mm~=200
    [a,b]=ndgrid(-1.5:1:1.5);
    x(:,1:2)=[b(:),a(:)]*(mm/1000);
end
locations=geom.pos_user;
locations(16,:)=[8000 0 -5];
for j=-2:2
    for k=-2:2
        h=(j+2)*5+(k+3);
        locations(16+h,:)=geom.pos_RIS(:)'+[sqrt(2)*j,1.4*k,sqrt(2)*j];
    end
end
voltage=zeros(41,16);m=complex(voltage);
for j=1:16
    v=locations-x(j,:);
    d=sqrt(sum(v.^2,2));
    z=pi*.5/.025*hypot(v(:,1),v(:,2))./d;
    t=besselj(1,z)./(2*z)+36*besselj(3,z)./z.^3;
    assert(min(t)>0)
    voltage(:,j)=t.*(.025./(4*pi*d))*sqrt(1e5/(1.380649e-23*2e8*235.3));
    m(:,j)=voltage(:,j).*exp((-2i*pi/.025)*d)*sqrt(100/101);
end
u=voltage.^2/101;
end

function r=ratios(S)
n=size(S,1);
idx=(1:n+1:n*n)'+n*n*(0:size(S,3)-1);
a=S(idx);S(idx)=0;
r=a./(1+reshape(sum(S,2),n,[]));
end

function z=one(t,i)
if iscell(t),z=t{i};else,z=t(i);end
end
