function rows=finite_alphabet(power,counts,coarse)
% Divide each sector into two parts to reduce the number of near ties in memory.
% Supply true for the original wider sectors (up to 2^20 words at once).
if nargin<3,coarse=false;end
% Independent sector cover. Use a rotated first sector and vectorized expansion.
[x,y]=ndgrid(0:9,0:9);pos=[y(:).';x(:).'];
rows=zeros(90,6);i=0;
for panel=15:16
    if panel==15, data=power; else, data=counts; end
    for j=1:numel(data)
        d=data(j);b=d.bits;k=d.target+1;
        if b==0,continue,end
        if panel==15
            z=d.dbm;dbm=z;a=[0;90;0;90];e=[30;30;70;70];
        else
            z=d.count;dbm=30;a=linspace(0,90,z)';
            if z==1,a=45;end
            e=50;
        end
        resp=exp(2i*pi/3*(sind(e).*[cosd(a),sind(a)])*pos);
        C=resp([k,setdiff(1:numel(a),k)],:);
        p=10^((dbm-30)/10)*10^(-73.88/10);
        W=reshape(d.weights,[],2);
        w=complex(W(:,1),W(:,2));
        c=C(1,:)-w.'*C(2:end,:);
        demand=(d.value/p)^(1/3)-sum(abs(w).^(4/3))/p^(1/3);
        assert(demand>0)
        cutoff=demand^.75;
        [peak,visits]=sectors(c,b,cutoff,C,p,coarse);
        assert(peak>=d.value-1e-10 && peak<=d.limit+1e-10)
        i=i+1;
        rows(i,:)=[panel,z,k-1,b,peak,visits];
    end
end
assert(i==90)
end

function [best,visits]=sectors(c,b,floor0,C,p,coarse)
v=2^b;
h=2*pi/v;
u=exp(1i*h*(0:v-1)).';
g=angle(c);origin=-.21*h;
events=unique([0,mod(g+h/2-origin,h),h])+origin;
if ~coarse
    events=unique([events (events(2:end)+events(1:end-1))/2]);
end
best=0;visits=0;
for a=2:numel(events)
    centre=(events(a-1)+events(a))*.5;
    span=(events(a)-events(a-1))*.5;
    Z=u*c;
    [~,index]=max(real(exp(-1i*centre)*Z),[],1);
    linear=sub2ind(size(Z),index,1:numel(c));
    f=Z(linear);
    z=sum(f)*exp(-1i*centre);
    head=abs(z)*cos(max(0,abs(angle(z))-span));
    room=head-floor0+1e-8;
    if room<0,continue,end
    D=(f-Z)*exp(-1i*centre);
    diff=real(D)*cos(span)-abs(imag(D))*sin(span);
    assert(min(diff,[],'all')>-1e-9);
    loss=max(0,diff);
    active=find(sum(loss<=room,1)>1);
    patterns=reshape(u(index),1,[]);
    available=room;
    for j=active
        [switches,take]=find(loss(:,j)<=available.');
        patterns=patterns(take,:);patterns(:,j)=u(switches);
        available=available(take)-loss(switches,j);
        available=available(:);
    end
    signals=p*abs(C*patterns.').^4;
    scores=signals(1,:)./(1+sum(signals(2:end,:),1));
    best=max(best,max(scores));
    visits=visits+numel(scores);
end
end
