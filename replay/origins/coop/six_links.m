function x=six_links(cfg)
% Independent MATLAB construction of geometry and scalar gains.
if cfg.single==0
    satlat=[-2.5 0 2.5];
    rows=4;
    cols=4;
else
    satlat=cfg.single;
    rows=6;
    cols=8;
    if isfield(cfg,'antenna_rows')
        assert(cfg.antenna_rows==4)
        rows=4;
        cols=12;
    end
end
lat=[-2 -2 0 0 2 2];
lon=[102 100 100 102 102 100];
J=numel(satlat);
N=rows*cols;
M=cfg.cells;
geo=position(0,100,36000000);
gt=position(0,100,0);
gain=(.025/(4*pi))^2/(1.380649e-23*235.3*1e8);
x=struct();
for i=1:6
    user=position(lat(i),lon(i),0);
    panel=position(lat(i),lon(i)+.001,0);
    normal=unit(user-panel);
    n=unit(geo);
    x.r(i,:)=repmat(flight(user-panel),1,M);
    x.gd(i,1)=conj(flight(geo-user));
    x.gr(i,:)=conj(flight(geo-panel)*steer(geo-panel,normal,[0;0;1],5,M/5,1,cfg.signed));
    x.gn(i,1)=1e7*gain*pattern(n,user-geo)/norm(user-geo)^2;
    x.gr_gain(i,1)=1e6*gain*pattern(n,panel-geo)/norm(panel-geo)^2;
    for j=1:J
        sat=position(satlat(j),100,550000);
        axis=-unit(sat);
        x.d(j,i,:)=flight(user-sat)*steer(user-sat,axis,[1;0;0],rows,cols,.25,cfg.signed);
        x.a(j,i,:)=flight(panel-sat)*steer(panel-sat,axis,[1;0;0],rows,cols,.25,cfg.signed);
        x.b(j,i,:)=conj(steer(sat-panel,normal,[0;0;1],5,M/5,1,cfg.signed));
        x.nn(j,i)=1e3*gain/norm(user-sat)^2;
        x.nr(j,i)=1e2*gain/norm(panel-sat)^2;
        x.t(j,:)=flight(gt-sat)*steer(gt-sat,axis,[1;0;0],rows,cols,.25,cfg.signed);
        degrees=atan2d(norm(cross(sat-gt,n)),dot(sat-gt,n));
        a=20*log10(20)+8.4;
        b=-1+15*log10(20);
        if degrees<sqrt(a-b)
            db=a-degrees^2;
        elseif degrees<4.75
            db=b;
        else
            assert(degrees<33.1)
            db=29-25*log10(degrees);
        end
        x.ng(j,1)=1e2*gain*10^(db/10)/norm(gt-sat)^2;
    end
end
assert(isequal(size(x.d),[J 6 N]))
end

function p=position(lat,lon,alt)
p=(6378000+alt)*[cosd(lat)*cosd(lon);cosd(lat)*sind(lon);sind(lat)];
end

function g=pattern(n,xyz)
v=80*pi*norm(cross(n,unit(xyz)));
if v<1e-5
    g=1-5*v^2/64;
else
    g=besselj(1,v)/(2*v)+36*besselj(3,v)/v^3;
end
end

function y=flight(d)
y=exp(80i*pi*norm(d));
end

function y=unit(x)
y=x/norm(x);
end

function y=steer(ray,axis,base,r,c,pitch,signed)
a=unit(base-axis*dot(axis,base));
b=cross(axis,a);
u=unit(ray);
h=dot(u,a);
v=dot(u,b);
if ~signed
    v=abs(v);
end
y=kron(exp(-80i*pi*pitch*h*(0:r-1)),exp(-80i*pi*pitch*v*(0:c-1)));
end
