function [W,report]=chapter_initial(C,gamma)
% Solve the original minimum-power SOCP and compare with a dual lower bound.
% Columns are rotated so that all desired gains are real and positive.
[j,n]=size(C);gamma=gamma(:);assert(numel(gamma)==j && all(gamma>0));
alpha=gamma./(1+gamma);
lambda=gamma./sum(abs(C).^2,2);
for step=1:80
    A=eye(n)+C'*(lambda.*C);A=(A+A')/2;
    L=A\C';F=C*L;z=real(diag(F));
    r=log(lambda.*z./alpha);
    assert(all(isfinite(r)) && min(z)>0);
    if max(abs(r))<=2e-12,break;end
    J=eye(j)-(abs(F).^2./z).*lambda.';
    direction=J\(-r);
    lambda=lambda.*exp(direction*min(1,3/max(abs(direction))));
end
assert(max(abs(r))<=2e-12 && min(lambda)>0);
B=L./z.';cross=abs(C*B).^2;cross(1:j+1:end)=0;
p=(diag(1./gamma)-cross)\ones(j,1);
assert(all(p>0 & isfinite(p)));
W=B.*sqrt(p).';
Z=C*W;s=diag(Z);Z(1:j+1:end)=0;
snr=abs(s).^2./(1+sum(abs(Z).^2,2));
power=norm(W,'fro')^2;
assert(power<=100 && max(abs(snr-gamma))<1e-8 && max(abs(imag(s)))<1e-8 && min(real(s))>0);
lo=0;scale=0;
for k=1:j
    M=A-(lambda(k)/alpha(k))*(C(k,:)'*C(k,:));
    M=(M+M')/2;
    lo=min(lo,min(eig(M)));scale=max(scale,norm(M,inf));
end
shift=-lo+64*n*eps*(1+scale);
lower=sum(lambda)/(1+shift);
gap=power-lower;
assert(gap>=-1e-8 && gap<1e-7);
report=[power lower gap step max(abs(snr-gamma))];
end
