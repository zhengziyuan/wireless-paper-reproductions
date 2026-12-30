function rows=check_pairs(groups)
% Check every ordered schedule, independently collecting paths from the
% destination to the source. Values on the reverse edges must agree.
rows=cell(size(groups));
for j=1:numel(groups)
    u=groups{j};
    m=u.layout(1);n=u.layout(2);k=u.layout(3);
    M=m*m;h=m-n+1;U=h*h;
    assert(u.shifts==U);
    ix=0:M-1;
    if k==0
        az=[0;90;0;90];el=[30;30;70;70];
    elseif k==1
        az=45;el=50;
    else
        ks=linspace(0,90,k);
        pick=round(linspace(1,k,min(4,k)));
        az=reshape(ks(pick),[],1);el=50*ones(size(az));
    end
    assert(max(abs(u.directions-[az el]),[],'all')<1e-10)
    if k==1
        assert(isempty(u.amplitude))
        rows{j}=struct('id',j,'compared',0,'peak',0,'events',0);
        continue
    end
    hf=exp(2i*pi/3*(sind(el).*cosd(az)*floor(ix/m)+sind(el).*sind(az)*mod(ix,m)));
    pq=nchoosek(1:numel(az),2);
    assert(isequal(pq,u.pairs+1))
    phase=angle(hf(pq(:,2),:).*conj(hf(pq(:,1),:)));
    g=(0:U-1)';v=0:n*n-1;
    win=1+floor(g/h)*m+mod(g,h)+floor(v/n)*m+mod(v,n);
    worst=0;nevents=0;
    for a=1:U
        for b=1:U
            prev=zeros(1,M);root=true(1,M);
            if a~=b
                prev(win(b,:))=win(a,:);
                root(win(a,:))=false;
            end
            st=find(root);
            len=ones(1,numel(st));d=phase(:,st);
            for o=1:numel(st)
                cursor=prev(st(o));
                while cursor~=0
                    len(o)=len(o)+1;d(:,o)=d(:,o)+phase(:,cursor);
                    cursor=prev(cursor);
                end
            end
            assert(sum(len)==M)
            got=bounds(d,len,M);
            lo=min(a,b);hi=max(a,b);
            col=(lo-1)*U-(lo-1)*(lo-2)/2+hi-lo+1;
            worst=max(worst,max(abs(got-u.amplitude(:,col))));
            nevents=nevents+M*size(pq,1);
        end
    end
    assert(worst<1e-8)
    rows{j}=struct('id',j,'compared',U^2*size(pq,1),'peak',worst,'events',nevents);
end
end

function val=bounds(delta,len,m)
% Half-angle event sweep in the opposite direction.
d=mod(-delta+pi,2*pi)-pi;
z=exp(0.5i*d./len)*len';
loc=repelem(1:numel(len),len);
r=len(loc);j=0:m-1;
offset=cumsum(len)-len;
v=(pi-d(:,loc)+2*pi*(j-offset(loc)))./(2*r);
[t,order]=sort(v,2);
amp=-2i*r.*sin(pi./(2*r));
% Reshape explicitly also for a single pair.
Z=cumsum([z,reshape(amp(order),size(order)).*exp(-1i*t)],2);
A=[zeros(size(z)),t];B=[t,pi*ones(size(z))];
x=mod(-angle(Z),2*pi);
gain=max(real(Z.*exp(1i*A)),real(Z.*exp(1i*B)));
ok=x>=A & x<=B;
gain(ok)=abs(Z(ok));
val=max(gain,[],2);
end
