function out=check_static(folder)
% Diagonal-price certificates in the physical aperture coordinates.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
v=jsondecode(fileread(fullfile(folder,'diagonal-prices.json')));
names=fieldnames(v);
errors=[0 0];listed=zeros(numel(names),3);
for j=1:numel(names)
    t=v.(names{j});
    dims=sscanf(t.code,'%dx%d-0x0-%d');
    assert(numel(dims)==3);
    listed(j,:)=dims(:)';
    [c,r]=ndgrid(0:dims(2)-1,0:dims(1)-1);
    az=linspace(-60,60,dims(3))';
    A=.1*exp(1i*pi/sqrt(2)*(sind(az)*r(:)'+cosd(az)*c(:)'));
    d=t.dual.price(:);w=t.dual.user_weights(:);
    assert(all(d>0)&&all(w>0)&&abs(sum(w)-1)<1e-10);
    B=(sqrt(w/sum(w)).*A)./sqrt(d(:)');
    ub=sum(d)*norm(B)^2;
    % Construct a correlation factor with unit diagonal for the relaxed
    % design. A non-rank-one factor does not realize a stationary phase.
    d=t.primal.price(:);w=t.primal.user_weights(:);
    assert(all(d>0)&&all(w>0)&&abs(sum(w)-1)<1e-10);
    M=diag(d)-A'*(w.*A);
    M=(M+M')/2;
    R=chol(M);
    V=R\eye(size(R));
    V=V./sqrt(sum(abs(V).^2,2));
    assert(max(abs(sum(abs(V).^2,2)-1))<1e-9);
    lb=min(sum(abs(A*V).^2,2));
    assert(isfinite(lb+ub)&&lb<=ub+1e-7);
    errors=max(errors,[abs(ub-t.upper) abs(lb-t.lower)/max(1,ub)]);
end
assert(size(unique(listed,'rows'),1)==127 && numel(names)==127)
assert(errors(1)<1e-8 && errors(2)<2e-5)
out=struct('cases',numel(names),'max_errors',errors);
end
