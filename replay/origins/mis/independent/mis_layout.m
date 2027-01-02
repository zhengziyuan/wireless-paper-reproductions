function g=mis_layout(code)
%MIS_LAYOUT Unit-pitch indices for two half-wavelength planar apertures.
p=sscanf(code,'%dx%d-%dx%d-%d');
assert(numel(p)==5 && all(p(1:2)>0) && all(p(3:4)>=0) && all(p(3:4)<=p(1:2)))
m=p(1:2)';
n=p(3:4)';
K=p(5);
assert(K>=2 && K<=32 && mod(K,2)==0)
M=prod(m);N=prod(n);
assert(N<M && (N>0 || all(n==0)))
% Row-major enumeration, column advances first.
[cc,rr]=ndgrid(0:m(2)-1,0:m(1)-1);
alpha=(-K+1:2:K-1)'*(60/(K-1));
A=exp(1i*pi/sqrt(2)*(cosd(alpha)*cc(:)'+sind(alpha)*rr(:)'));
if m(1)==1
    % A one-row horizontal aperture sees identical paired azimuths.
    L=K/2;
    assert(max(abs(A(1:L,:)-flipud(A(L+1:end,:))),[],'all')<1e-11)
    lift=[1:L,L:-1:1]';
else
    L=K;
    lift=(1:K)';
end
g=struct('code',code,'first',m,'second',n,'K',K,'M',M,'N',N,...
    'A',A(1:L,:),'L',L,'lift',lift,'D',1,'cells',zeros(0,1));
if N>0
    [dx,dy]=ndgrid(0:m(2)-n(2),0:m(1)-n(1));
    [cx,cy]=ndgrid(0:n(2)-1,0:n(1)-1);
    g.cells=1+cy(:)*m(2)+cx(:)+(dy(:)*m(2)+dx(:))';
    g.D=size(g.cells,2);
    g.local=g.A(:,g.cells(:,1));
    g.origin=g.A(:,g.cells(1,:));
    g.rows=(1:L)';
end
% The seed is geometry-specific. No outcome or article value enters it.
g.seed=20261130+(((m(1)*67+m(2))*67+n(1))*67+n(2))*37+K;
assert(g.seed>0 && g.seed<2^32)
end
