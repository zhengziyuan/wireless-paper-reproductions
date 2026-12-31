function [summary,worst]=verify_beam()
% Test the historical coefficients and the corrected surrogate independently.
% This diagnostic retains the historical b=0 response on both hemispheres.
home=fileparts(mfilename('fullpath'));
reference=jsondecode(fileread(fullfile(home,'changes.json')));
[az,el]=meshgrid(-180:36:180,-45:18:45);
templates=((az>=18 & az<=36 & el>=18 & el<=36) | (az>=126 & az<=144 & el>=0 & el<=18));
d=double(templates(:));
rays=[cosd(el(:)).*cosd(az(:)),cosd(el(:)).*sind(az(:)),sind(el(:))]';
summary=zeros(5,4,7);
for m=4:8
    draws=readmatrix(fullfile(home,'draws',sprintf('m%dk3.csv',m)),...
               'FileType','text','Delimiter',',');
    for j=1:100
        sample=draws(j,:);
        [F,S,W0]=initial(m,sample,rays);
        p=sum(abs(S'*W0).^2,2);
        scale=(p'*p)/(p'*d);
        target=scale*d;
        start=value(F,S,W0,target);
        u=sum(abs(S).^2,1)';
        weight=10/(target'*target);
        L=weight*(6*sum(u.^2)+2*(target'*u));
        for mode=1:4
            flag=ismember(mode,[1 3]); signMM=2*(mode>=3)-1;
            W=W0;
            last=start;
            count=0;
            first=0;
            for it=1:50
                % Auxiliary variables use the effective complex amplitudes.
                receive=F'*W;
                wanted=diag(receive(:,1:3));
                receive(1:4:9)=0;
                noise=.001+sum(abs(receive).^2,2);
                eta=wanted./(noise+abs(wanted).^2);
                ck=(1+abs(wanted).^2./noise)/log(2);
                Q=F*diag(ck.*abs(eta).^2)*F';
                if flag, eta=conj(eta); end
                C=[F*diag(ck.*eta),zeros(m,m)];
                residual=real(diag(S'*(W*W')*S))-target;
                G=2*weight*S*diag(residual)*S'*W;
                left=.5*(Q+Q')+L*eye(m);
                rhs=C+signMM*(L*W-G);
                Wnext=left\rhs;
                if norm(Wnext,'fro')>1
                    % Independent scalar bisection. Choose the feasible
                    % endpoint and solve with the shifted dense matrix.
                    [U,q]=eig(left,'vector');
                    wgt=sum(abs(U'*rhs).^2,2);
                    lo=0; hi=norm(rhs,'fro')*(1+1e-12);
                    for b=1:52
                        dual=(lo+hi)/2;
                        if sum(wgt./(q+dual).^2)>1
                            lo=dual;
                        else
                            hi=dual;
                        end
                    end
                    Wnext=(left+hi*eye(m))\rhs;
                end
                assert(norm(Wnext,'fro')<=1+1e-10);
                current=value(F,S,Wnext,target);
                count=count+(current<last-1e-10);
                if it==1, first=current-start; end
                last=current; W=Wnext;
            end
            change=last-start;
            z=[first<-1e-10,count,change<-1e-10,first/100,change/100,max(0,change)/100,1];
            summary(m-3,mode,:)=summary(m-3,mode,:)+reshape(z,1,1,7);
        end
    end
end
worst=0;
for m=4:8
    for t=1:4
        s=reference.rows(m-3).schemes(t);
        got=reshape(summary(m-3,t,:),1,[]);
        expected=[s.first_falls,s.all_falls,s.rejected,s.first_change,s.final_change,s.with_rejection,100];
        worst=max(worst,max(abs(got-expected)));
    end
end
fprintf('Beam ablation max absolute difference %.6g\n',worst);
assert(worst<1e-6);
end


function score=value(F,S,W,d)
x=abs(F'*W).^2;
desired=diag(x(:,1:3)); x(1:4:9)=0;
noise=.001+sum(x,2);
pattern=sum(abs(W'*S).^2,1)';
score=sum(log2(1+desired./noise))-10*norm(pattern-d)^2/(d'*d);
end


function [F,S,W]=initial(m,s,rays)
n=m*3;
a=reshape(s(2:n+1)+1i*s(2+n:1+2*n),m,3);
W=[a,eye(m)]/sqrt(3+m);
draw=s(2+2*n:end);
v=reshape(draw(1:48),8,6);
tap=.05*(v(5:6,:)+1i*v(7:8,:));
u=direction(reshape(v(1:4,:),2,[]));
r=draw(end-11:end);
bs=[zeros(m,1),.05*((1:m)'-(1+m)/2),zeros(m,1)];
[ix,iy]=ndgrid(-2.5:2.5);
surface=[.05*ix(:)+10,.05*iy(:),zeros(36,1)];
A=@(d)sqrt(2)*exp(20i*pi*(bs*d));
B=@(d)sqrt(2)*exp(20i*pi*(surface*d));
br=.05*(r(9:10)+1i*r(11:12));
T=A(direction(reshape(r([1 2 5 6]),2,[])))*diag(br)*B(direction(reshape(r([3 4 7 8]),2,[])))';
F=zeros(m,3);
for k=1:3
    block=[2*k-1,2*k];
    F(:,k)=A(u(:,block))*tap(:,k)+.1*T*B(u(:,block+6))*tap(:,k+3);
end
S=A(rays)+T*B(rays);
end


function y=direction(q)
u=(q(1,:)-.5)*2*pi;
w=(q(2,:)-.5)*2*pi/3;
y=[cos(u).*cos(w);sin(u).*cos(w);sin(w)];
end
