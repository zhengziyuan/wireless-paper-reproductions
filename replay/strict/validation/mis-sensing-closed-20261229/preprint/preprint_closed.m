function out=preprint_closed(file)
% Independent array sum for 58 v1-only power and angular settings.
if nargin<1,file=fullfile(fileparts(mfilename('fullpath')),'additional.json');end
z=jsondecode(fileread(file));
assert(numel(z)==58);
result=cell(numel(z),1);
for i=1:numel(z)
    p=z(i);
    m=p.ms1(1);n=p.ms2(1);
    h=m-n;
    assert(m==p.ms1(2) && n==p.ms2(2) && h>0 && ismember(m,[10,20]));
    [az,el]=ndgrid(linspace(0,90,p.Kphi),linspace(30,70,p.Ktheta));
    a=deg2rad(az(:));e=deg2rad(el(:));
    X=sin(e).*cos(a);Y=sin(e).*sin(a);
    r=floor(h*X+.5);c=floor(h*Y+.5);
    assert(all(r>=0 & c>=0 & r<=h & c<=h));
    [R,C]=ndgrid(0:m-1);
    [U,V]=ndgrid(0:n-1);
    T=exp(-1i*pi/(3*h)*(R.^2+C.^2));
    Z=exp(1i*pi/(3*h)*(U.^2+V.^2));
    A=exp((2i*pi/3)*(X*R(:).'+Y*C(:).'));
    g=zeros(numel(a));
    for k=1:numel(r)
        F=T;
        row=r(k)+(1:n);col=c(k)+(1:n);
        F(row,col)=F(row,col).*Z;
        assert(max(abs(abs(F)-1),[],'all')<1e-14);
        g(:,k)=abs(A*F(:)).^2;
    end
    eta=10^((-73.88+p.power_dbm-30)/10)*g.^2;
    ratios=diag(eta)./(1+sum(eta-diag(diag(eta)),1).');
    assert(all(isfinite(ratios) & ratios>0));
    result{i}=struct('index',i-1,'choices',r*(h+1)+c,'gain',g,'target',ratios,'minimum',min(ratios));
end
out=struct('records',{result},'count',numel(result));
end
