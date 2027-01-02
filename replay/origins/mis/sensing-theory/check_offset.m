function stats=check_offset(base,folder)
%CHECK_OFFSET Independent 2D aperture sums and tangent bounds on the circle.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(base)
    root=fileparts(fileparts(fileparts(here)));
    base=fullfile(root,'strict','validation','mis-sensing-closed-20261229');
end
if nargin<2 || isempty(folder),folder=here;end
cfg=jsondecode(fileread(fullfile(base,'settings.json')));
more=jsondecode(fileread(fullfile(base,'preprint','additional.json')));
data=jsondecode(fileread(fullfile(folder,'phase-offset.json')));
assert(numel(cfg.points)==92 && numel(more)==58 && numel(data)==592)
peak=0;ix=0;arcs=0;level=0;
for j=0:149
    if j<92,cfg0=one(cfg.points,j+1);else,cfg0=one(more,j-91);end
    m=cfg0.ms1(1);
    n=cfg0.ms2(1);
    if m==n
        assert(j==41 || j==50)
        continue
    end
    [U,V,fixed]=sums(cfg0);
    [k,s]=size(U);
    eyeK=1-eye(k);
    for law={'single_PRI','archive'}
        if strcmp(law{1},'archive'),e0=(.04*.0016)^2/.001;else,e0=10^(-7.388);end
        eta=e0*10^((cfg0.power_dbm-30)/10);
        for choice={'round','scan'}
            ix=ix+1;
            q=one(data,ix);
            assert(q.index==j && strcmp(q.law,law{1}) && strcmp(q.choice,choice{1}))
            if strcmp(q.choice,'round'),flag=fixed(:)==(0:s-1);else,flag=true(k,s);end
            assert(q.angle_rad>=0 && q.angle_rad<2*pi)
            initial=value(U,V,eta,0,eyeK,flag,q.start);
            actual=value(U,V,eta,q.angle_rad,eyeK,flag,q.slots);
            peak=max([peak,abs(initial/q.initial-1),abs(actual/q.achieved-1)]);
            assert(q.lower<actual && q.upper>actual && 10*log10(q.upper/q.lower)<2.0001e-6)
            [tested,deepest]=reject(U,V,eta,eyeK,flag,q.upper);
            arcs=arcs+tested;
            level=max(deepest,level);
            if strcmp(q.choice,'round')
                lower=q.lower;start=initial;
            else
                assert(q.upper>lower && initial>=start*(1-1e-9))
            end
        end
    end
end
assert(ix==592 && peak<1e-8)
stats=struct('records',ix,'arcs',arcs,'max_level',level,'max_relative_error',peak);
end

function [U,V,fixed]=sums(c)
m=c.ms1(1);n=c.ms2(1);gap=m-n;
[r,t]=ndgrid(0:m-1);
[i,j]=ndgrid(0:n-1);
az=linspace(0,90,c.Kphi);
if numel(az)==1,az=45;end
pol=linspace(30,70,c.Ktheta);
if numel(pol)==1,pol=50;end
[a,b]=ndgrid(az,pol);
u=sind(b(:)).*cosd(a(:));v=sind(b(:)).*sind(a(:));
fixed=(gap+1)*floor(gap*u+.5+1e-13)+floor(gap*v+.5+1e-13);
% Opposite convention to the Python implementation. Conjugate the
% whole response after explicitly forming the two finite aperture sums.
primary=exp(1i*pi/(3*gap)*(r.^2+t.^2));
secondary=exp(-1i*pi/(3*gap)*(i.^2+j.^2));
Z=exp(-2i*pi/3*(u*r(:).'+v*t(:).'));
U=complex(zeros(numel(u),(gap+1)^2));V=U;
for p=0:gap
    for q=0:gap
        h=p*(gap+1)+q+1;
        a=primary;
        F=a(p+1:p+n,q+1:q+n).*secondary;
        a(p+1:p+n,q+1:q+n)=0;
        d=zeros(m);
        d(p+1:p+n,q+1:q+n)=F;
        U(:,h)=conj(Z*a(:));V(:,h)=conj(Z*d(:));
    end
end
end

function g=value(U,V,eta,x,opp,flag,ids)
e=eta*abs(U+exp(1i*x)*V).^4;
r=e./(1+opp*e);
r(~flag)=-1;
z=max(r,[],2);
g=min(z);
y=r(sub2ind(size(r),(1:numel(ids))',ids(:)+1));
assert(g>0 && max(abs(y./z-1))<1e-9)
end

function [nodes,depth]=reject(U,V,eta,opp,legal,t)
% D=E_k-t(1+sum_{j~=k}E_j). At each midpoint form its value and
% slope. The magnitude of the second derivative of |F|^4 is bounded
% via |(|F|^2)'|, |(|F|^2)''| <= 2 |U| |V| and |F| <= |U|+|V|.
r=1.e-9;
a=abs(U)+r;b=abs(V)+r;
d2=eta*(8*(a.*b).^2+4*(a+b).^2.*a.*b);
d2=d2+t*(opp*d2);
nodes=0;
at=pi;h=pi;
for depth=1:42
    assert(numel(at)<=16000)
    nodes=nodes+numel(at);
    z=V.*reshape(exp(1i*at),1,1,[]);
    w=U+z;
    hi=eta*(abs(w)+r).^4;
    lo=eta*max(0,abs(w)-r).^4;
    up=hi*(1+1e-12)-t*(1-1e-12)*(1+pagemtimes(opp,lo));
    slope=-4*eta*abs(w).^2.*imag(conj(w).*z);
    slope=slope-t*pagemtimes(opp,slope);
    top=up+h*abs(slope)+(.5*h^2+h*1e-11)*d2;
    closed=any(all((top<0) | ~legal,2),1);
    live=at(~closed(:));
    if isempty(live),return,end
    h=h/2;
    at=[live(:)-h;live(:)+h];
end
error('Unresolved circle')
end

function out=one(data,j)
if iscell(data),out=data{j};else,out=data(j);end
end
