function [gap,score,err,projection_error]=chapter_lift(s)
assert(isequal(size(s.z),[26 1000]) && isequal(size(s.V),[26 26]));
assert(max(abs(abs(s.phi)-1))<1e-11 && max(abs(abs(s.selected)-1))<1e-11);
assert(max(abs(s.V-s.V'),[],'all')<1e-11 && max(abs(diag(s.V)-1))<1e-11);
[U,E]=eig((s.V+s.V')/2,'vector');
assert(min(E)>-1e-11);
F=0; D=complex(zeros(26));
for u=1:6
    H=[squeeze(s.cascade(u,:,:));s.direct(u,:)]*s.W;
    z=s.qt(u); e=zeros(26,1);e(end)=1;
    linear=conj(z)*H(:,u);
    other=H(:,setdiff(1:16,u));
    Q=linear*e'+e*linear'-abs(z)^2*(other*other');
    % The direct term can be kept on the constrained last diagonal.
    % Match the supplied dual by removing that linear constant from Q.
    t=2*real(linear(end));
    Q(end,end)=Q(end,end)-t;
    g=1+t-abs(z)^2+real(trace(Q*s.V));
    assert(g>0);
    F=F+log2(g);
    D=D+Q/(g*log(2));
end
A=diag(s.dual)-D;
gap=real(trace(A*s.V));
assert(min(eig((A+A')/2))>=-1e-12 && gap>=-1e-11 && gap<=1e-7 && abs(s.gain-F)<1e-10);
T=(U*diag(sqrt(max(E,0)))*U')*s.z;
assert(min(abs(T),[],'all')>=1e-14);
p=-angle(T(1:25,:)./T(end,:));
ph=[s.phi exp(1i*p) s.selected];
Z=zeros(6,size(ph,2));
for u=1:6
    H=squeeze(s.cascade(u,:,:));
    Y=(ph.'*H+s.direct(u,:))*s.W;
    z=s.qt(u);
    Z(u,:)=(1+2*real(conj(z)*Y(:,u))-abs(z)^2*(1+sum(abs(Y(:,setdiff(1:16,u))).^2,2))).';
end
inside=all(Z>0,1);
assert(inside(1) && inside(end));
f=-inf(1,size(Z,2));f(inside)=sum(log2(Z(:,inside)),1);
score=f(end);
projection_error=abs(max(f(1:end-1))-score);
assert(abs(score-s.rounded)<1e-10 && score<=F+gap+1e-8 && projection_error<1e-7);
H=s.direct;
for j=1:25
    H=H+s.selected(j)*squeeze(s.cascade(:,j,:));
end
M=[H;s.nhu]*s.W;
signal=diag(M);
v=abs(signal).^2./(1+sum(abs(M-diag(signal)).^2,2));
rate=sum(log2(1+v(1:6)));
err=max([abs(v-s.sinr);abs(rate-s.rate)]);
assert(err<1e-8 && min(v(7:end))>=10^.3-1e-5 && norm(s.W,'fro')^2<=100+1e-5);
end
