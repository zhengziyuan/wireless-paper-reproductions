function out=link_gates(X)
% Position and directional derivatives at the common all-zero rotation.
assert(size(X,2)==20 && all(isfinite(X),'all'))
out=zeros(size(X,1),24);
for i=1:size(X,1)
    R=X(i,2); C=X(i,3); b=X(i,4);
    assert(ismember(b,[0 2]))
    departure=reshape(X(i,5:10),3,2);
    arrival=reshape(X(i,11:16),3,2);
    g=X(i,17:18)+1i*X(i,19:20);
    H=zeros(R*C,36,7);
    for j=1:2
        [u,du]=aperture(R,C,0,departure(:,j),b);
        [v,dv]=aperture(6,6,10,arrival(:,j),b);
        H(:,:,1)=H(:,:,1)+g(j)*(u*v');
        for t=1:3
            H(:,:,1+t)=H(:,:,1+t)+g(j)*(du(:,t)*v');
            H(:,:,4+t)=H(:,:,4+t)+g(j)*(u*dv(:,t)');
        end
    end
    cs=[departure(3,:) arrival(3,:)];
    out(i,1:3)=[X(i,1) ~any(H(:,:,1),'all') min(abs(cs))];
    if out(i,2),assert(~any(H,'all'));end
    for t=1:7
        B=H(:,:,t); a=sum(B,'all');
        out(i,3*t+(1:3))=[norm(B,'fro') real(a) imag(a)];
    end
end
end

function [h,dh]=aperture(R,C,shift,d,b)
assert(abs(norm(d)-1)<1e-14 && abs(d(3))>1e-10)
h=zeros(R*C,1); dh=zeros(R*C,3);
if d(3)<=0,return;end
[x,y]=ndgrid((0:R-1)-(R-1)/2,(0:C-1)-(C-1)/2);
x=.05*x(:); y=.05*y(:);
wave=20*pi;
p=exp(1i*wave*((x+shift)*d(1)+y*d(2)));
a=sqrt(2*(b+1))*d(3)^(b/2);
h=a*p;
normal=(b/2)*[-d(2) d(1) 0]/d(3);
slope=wave*[y*d(3),-x*d(3),x*d(2)-y*d(1)];
dh=h.*(normal+1i*slope);
end
