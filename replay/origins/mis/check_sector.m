function out=check_sector(folder)
%CHECK_SECTOR Check all angular witnesses and the weighted derivative.
% The continuous enclosure itself is recomputed in Python.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
q=jsondecode(fileread(fullfile(folder,'sector.json')));
[az,polar]=ndgrid([0 45 90],[30 50 70]);
[c,r]=ndgrid(0:19,0:19);[j,i]=ndgrid(0:15,0:15);
p=complex(q.phi(:,1),q.phi(:,2));u=complex(q.theta(:,1),q.theta(:,2));
assert(max(abs(abs([p;u])-1))<1e-12 && isequal(q.point.slots,q.dense.slots))
eta=10^(-73.88/10);eps0=1e-12/eta;
g=zeros(656,1);z=[];n=0;d=0;
w=q.test.weights(:);
assert(min(w)>=0 && abs(sum(w)-1)<1e-9)
lower=Inf;upper=Inf;
for k=1:9
    y=q.levels(k);pos=q.point.slots(k);
    assert(y.target==k-1 && pos==y.slot && pos>=0 && pos<25)
    v=p;cells=1+20*(i(:)+floor(pos/5))+j(:)+mod(pos,5);
    v(cells)=v(cells).*u;
    if iscell(q.cuts), m=q.cuts{k};else,m=squeeze(q.cuts(k,:,:));end
    m=reshape(m,[],2);
    assert(all(abs(m(:,1)-az(k))>=22.5-1e-8 | abs(m(:,2)-polar(k))>=10-1e-8))
    assert(all(m(:,1)>=-1e-8 & m(:,1)<=90+1e-8 & m(:,2)>=30-1e-8 & m(:,2)<=70+1e-8))
    a=[az(k);m(:,1);y.sample(1)];t=[polar(k);m(:,2);y.sample(2)];
    A=exp(2i*pi/3*sind(t).*(cosd(a)*r(:)'+sind(a)*c(:)'));
    F=A*v;P=abs(F).^2;
    below=10*log10(P(1)^2/(y.bound^4+eps0));
    above=10*log10(P(1)^2/(abs(F(end))^4+eps0));
    lower=min(lower,below);upper=min(upper,above);
    assert(max(abs(F(2:end)))<y.bound+1e-8)
    d=max([d,abs(below-y.lower),abs(above-y.upper),abs(y.signal-eta*P(1)^2),abs(y.voltage-abs(F(end)))]);
    idx=2:numel(F)-1;
    b=w(n+1:n+numel(idx));n=n+numel(idx);
    z=[z;log(P(1)^2./(P(idx).^2+eps0))]; %#ok<AGROW>
    J=-4*imag(conj(F).*(A.*v.'));
    h=J(1,:)'*(sum(b)/P(1))-J(idx,:)'*(b.*P(idx)./(P(idx).^2+eps0));
    g=g+[h;h(cells)];
end
wt=exp((min(z)-z)/q.mu);wt=wt/sum(wt);
d=max([d,max(abs(w-wt)),abs(norm(g)-q.test.gradient),abs((w'*z)*(10/log(10))-q.test.weighted),...
       abs(lower-q.lower),abs(upper-q.upper)]);
assert(n==numel(w) && d<2e-7 && upper-lower<=.00101)
out=struct('active_samples',n,'lower',lower,'upper',upper,'gradient',norm(g),'error',d);
end
