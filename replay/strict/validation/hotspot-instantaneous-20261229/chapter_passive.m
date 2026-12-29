function [next,report,control]=chapter_passive(d,R,phi,W,a,z)
% Original SDP and all 1,000 Gaussian rounds, including the incumbent.
[u,m,n]=size(R);J=size(W,2);c=zeros(u,1);B=zeros(m+1,m+1,u);
assert(isequal(size(z),[m+1,1000]) && J==n && numel(phi)==m);
blocks=cell(1,u);
for k=1:u
    G=[reshape(R(k,:,:),m,n);d(k,:)]*W;
    blocks{k}=G;
    sig=G(:,k);
    c(k)=1+2*real(conj(a(k))*sig(end))-abs(a(k))^2;
    G(:,k)=0;
    D=-abs(a(k))^2*(G*G');
    D(1:m,end)=D(1:m,end)+conj(a(k))*sig(1:m);
    D(end,1:m)=D(end,1:m)+a(k)*sig(1:m)';
    B(:,:,k)=(D+D')/2;
end
[V,s,y]=chapter_sdp(c,B,phi);
[U,e]=eig((V+V')/2,'vector');
root=U*diag(sqrt(max(e,0)))*U';Y=root*z;
assert(min(abs(Y),[],'all')>1e-14);
x=conj(Y(1:m,:)./Y(end,:));
trial=[phi(:),x./abs(x)];
phase=[trial.',ones(size(trial,2),1)];
values=zeros(u,size(phase,1));
for k=1:u
    A=phase*blocks{k};signal=A(:,k);A(:,k)=0;
    values(k,:)=(1+2*real(conj(a(k))*signal)-abs(a(k))^2*(1+sum(abs(A).^2,2))).';
end
valid=all(values>0,1);assert(valid(1));
obj=-inf(1,size(phase,1));
obj(valid)=sum(log2(values(:,valid)),1);
[val,idx]=max(obj);
next=trial(:,idx);
unit=max(abs(abs(trial)-1),[],'all');rooterr=max(abs(root*root-V),[],'all');
assert(unit<1e-10 && rooterr<1e-10 && val<=s(5)+s(1)+1e-7);
report=[s(1:4),rooterr,unit,s(5),val,obj(1),idx-1,sum(~valid),s(6:7)];
if nargout>2
    control=struct('V',V,'dual',y,'gain',s(5),'rounded',val,'qt',a,'z',z,'W',W,...
         'selected',next,'phi',phi(:),'direct',d,'cascade',R);
end
end
