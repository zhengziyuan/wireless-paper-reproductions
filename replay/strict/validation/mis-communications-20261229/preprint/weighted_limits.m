function result=weighted_limits(weights)
% A separate field construction and Hermitian eigenvalue check.
if nargin==0
    weights=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'weights.json')));
end
result=cell(numel(weights),1);
for j=1:numel(weights)
    s=weights(j);
    R=s.key(1);C=s.key(2);K=s.key(3);
    az=linspace(-60,60,K)';
    B=zeros(K,R*C);
    for k=1:K
        u=exp(1i*pi*cosd(az(k))*sind(45)*(0:R-1));
        v=exp(1i*pi*sind(az(k))*sind(45)*(0:C-1));
        B(k,:)=kron(u,v);
    end
    x=s.w(:);y=s.v(:);
    assert(numel(x)==K && numel(y)==R*C)
    assert(all(x>0) && all(y>0) && abs(sum(x)-1)<1e-10 && abs(sum(y)-1)<1e-10)
    Y=x/sum(x);Z=y/sum(y);
    W=(B.*sqrt(Y))*(B'./Z).*sqrt(Y');
    G=B*B';
    bound=.01*max(eig((W+W')/2));
    uniform=.01*R*C*max(eig((G+G')/2))/K;
    result{j}=struct('key',s.key(:)','upper',bound,'uniform',uniform);
end
end
