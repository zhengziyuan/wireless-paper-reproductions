function result=verify_parameters()
% Independent fixed-design comparisons on the first channel at every main
% setting. Evaluate actual aperture weights, normalized two-sided weights,
% historical two-sided weights, and a unit variance for each path tap.
home=fileparts(mfilename('fullpath'));
data=jsondecode(fileread(fullfile(home,'parameters.json')));
assert(numel(data)==390);
files=dir(fullfile(home,'samples','cases-*.json'));
targets={'base','normalized','two_sided','unit'};
bank=cell(8,6);
delta=zeros(4,3);
used=false(390,1);
for j=1:numel(files)
    samples=jsondecode(fileread(fullfile(home,'samples',files(j).name)));
    for k=1:numel(samples)
        sample=samples(k);
        key=sample.id+1;
        if key>390, continue; end
        ref=data(key);
        assert(key==ref.id+1 && ~used(key) && ref.n==100);
        used(key)=true;
        c=sample.config(:);
        m=prod(c(1:2)); K=c(3);
        if isempty(bank{m,K})
            f=fullfile(home,'draws',sprintf('m%dk%d.csv',m,K));
            pts=readmatrix(f,'Delimiter',',');
            bank{m,K}=pts(1,:);
        end
        for l=1:4
            score=compute(sample,bank{m,K},l);
            fields=@(suffix)ref.(['first_',targets{l},'_',suffix]);
            expected=[fields('rate'),fields('nmse'),fields('utility')];
            err=abs(score-expected)./max(1,abs(expected));
            delta(l,:)=max(delta(l,:),err);
            assert(all(isfinite(score))&&max(err)<1e-8,'control %d, mode %d',key-1,l);
        end
    end
end
assert(all(used));
result=struct('modes',{targets},'cases',nnz(used),'max_error',delta);
end


function scores=compute(s,bank,mode)
c=s.config(:); m=prod(c(1:2)); k=c(3);
assert(bank(1)==1&&s.record(1)==1);
W=reshape(s.beam(1,:)+1i*s.beam(2,:),m+k,m).';
t=(s.phase(1,:)+1i*s.phase(2,:)).';
z=bank(2+2*m*k:end);
direct=reshape(z(1:16*k),8,[]);
connect=z(end-11:end);
ub=convert(reshape(direct(1:4,1:k),2,[]));
ur=convert(reshape(direct(1:4,k+1:end),2,[]));
raw=direct(5:6,:)+1i*direct(7:8,:);
links=connect(9:10)+1i*connect(11:12);
if mode==4
    b=raw(:,1:k)/sqrt(2);
    h=raw(:,k+1:end)/sqrt(2);
    g=links/sqrt(2);
else
    b=.05*raw(:,1:k);
    h=.005*raw(:,k+1:end);
    g=.05*links;
end
[az,el]=meshgrid(-180:36:180,-45:18:45);
target=double((az>=18&az<=36&el>=18&el<=36)|(az>=126&az<=144&el>=0&el<=18));
d=target(:);
U=[cosd(az(:)).*cosd(el(:)),sind(az(:)).*cosd(el(:)),sind(el(:))]';
A=array(c(1),c(2),0,c(4),s.angle(1:3),[ub,U,convert(reshape(connect([1 2 5 6]),2,[]))],mode);
Y=A(:,1:2*k).*b(:).';
B=[Y(:,1:2:end)+Y(:,2:2:end),A(:,2*k+1:end-2)];
if c(8)>=0
    S=array(6,6,10,c(4),s.angle(4:6),[ur,U,convert(reshape(connect([3 4 7 8]),2,[]))],mode);
    Z=S(:,1:2*k).*h(:).';
    R=[Z(:,1:2:end)+Z(:,2:2:end),S(:,2*k+1:end-2)];
    % Rank-two product before the direct field and interference sums.
    B=B+A(:,end-1:end)*diag(g)*(S(:,end-1:end)'*(t.*R));
end
Y=abs(W'*B).^2;
wanted=diag(Y(:,1:k));
for i=1:k, Y(i,i)=0; end
rate=sum(log2(1+wanted./(.001+sum(Y(:,1:k),1)')));
p=sum(Y(:,k+1:end),1).';
inverse=(d'*p)/(p'*p);
nmse=norm(inverse*p-d)^2/(d'*d);
scores=[rate,nmse,rate-c(6)*nmse];
end


function u=convert(a)
az=pi*(2*a(1,:)-1);
el=(pi/3)*(2*a(2,:)-1);
u=[cos(el).*cos(az);cos(el).*sin(az);sin(el)];
end


function A=array(m,n,c,b,r,u,mode)
% The unit spherical mean of a two-sided isotropic response requires unit
% gain. An exponent of zero in the old gain routine returned gain two.
x=cos(r); y=sin(r);
Q=[1 0 0;0 x(1) -y(1);0 y(1) x(1)]*...
  [x(2) 0 y(2);0 1 0;-y(2) 0 x(2)]*[x(3) -y(3) 0;y(3) x(3) 0;0 0 1];
[ax,ay]=ndgrid((1:m)-(m+1)/2,(1:n)-(n+1)/2);
sites=(.05*Q(:,1:2)*[ax(:),ay(:)]').'+[c 0 0];
D=Q(:,3)'*u;
if b==2
    gain=sqrt(6)*max(0,D);
elseif mode==2
    gain=1;
elseif mode==3
    gain=sqrt(2);
else
    gain=sqrt(2)*(D>0);
end
A=gain.*exp((20i*pi)*(sites*u));
end
