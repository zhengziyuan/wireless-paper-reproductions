function out=check_echo(folder)
%CHECK_ECHO Independent R2022b evaluation of both echo normalization conventions.
if nargin==0,folder=fullfile(fileparts(mfilename('fullpath')),'echo');end
files=dir(fullfile(folder,'cases-*.json'));
items=0; powers=0; directions=0; checks=zeros(1,9); passes=0; plates=0;
ref=[10^(-73.88/10) (.04*.0016)^2/.001];
keys={'single_PRI','archive'};
for file=1:numel(files)
    q=jsondecode(fileread(fullfile(folder,files(file).name)));
    for i=1:numel(q)
        record=getrow(q,i);
        s=record.scene;
        m=s.ms1(1);n=s.ms2(1);
        M=m*m;N=n*n;
        k=s.Kphi*s.Ktheta;
        [az,pol]=ndgrid(uniform(0,90,s.Kphi),uniform(30,70,s.Ktheta));
        xy=[sind(pol(:)).*cosd(az(:)),sind(pol(:)).*sind(az(:))];
        [c,r]=ndgrid(0:m-1,0:m-1);
        A=exp((2i*pi/3)*(xy(:,1)*r(:)'+xy(:,2)*c(:)'));
        D=offsets(m,n);
        values=ref*10^((s.power_dbm-30)/10);
        for b=1:2
            z=record.designs.(keys{b});
            phi=unit(z.phi);theta=unit(z.theta);
            assert(numel(phi)==M && numel(theta)==N)
            V=states(phi,theta,D);
            F=A*V;
            ratio=values(b);
            [gamma,den,S]=simultaneous(F,ratio);
            [other,~,~]=simultaneous(F,values(3-b));
            sol=z.solution; cert=z.certificate;
            take=sol.schedule(:)+1;
            index=sub2ind(size(F),(1:k)',take);
            y=gamma(index);
            ydb=10*log10(y);
            [reach,~]=max(gamma,[],2);
            assert(max(abs(10*log10(S(index))-sol.snr(:)))<1e-8)
            assert(max(abs(den(index)-1-sol.interference(:)))<1e-7)
            assert(numel(unique(take))==sol.offset_count)
            % Differentiate log echo and the total interfering echoes
            % separately in each receiving slot.
            jac=zeros(k,M+N);
            for target=1:k
                slot=take(target);
                term=A.*V(:,slot).';
                dp=2*real(1i*term.*conj(F(:,slot)));
                ds=2*ratio*abs(F(:,slot)).^2.*dp;
                keep=(1:k)~=target;
                a=ds(target,:)/S(target,slot)-sum(ds(keep,:),1)/den(target,slot);
                jac(target,:)=[a a(D(slot,:))];
            end
            w=cert.multipliers(:);
            grad=norm(w'*jac);
            slack=w'*(log(y)-min(log(y)));
            assert(abs(sum(w)-1)<1e-9 && min(w)>-1e-12)
            ce=0;
            if m>n
                [cc,rr]=ndgrid(0:n-1,0:n-1);
                x=exp((-1i*pi/(3*(m-n)))*(r(:).^2+c(:).^2));
                h=exp((1i*pi/(3*(m-n)))*(rr(:).^2+cc(:).^2));
                C=simultaneous(A*states(x,h,D),ratio);
                pos=floor((m-n)*xy+.5+1e-13);
                select=1+pos(:,1)*(m-n+1)+pos(:,2);
                normed=C(sub2ind(size(C),(1:k)',select));
                ce=max([abs(10*log10(normed)-z.controls.analytic.per_target(:));...
                    abs(10*log10(max(C,[],2))-z.controls.assigned.per_target(:))]);
                assert(isequal(select-1,z.controls.analytic.schedule(:)))
                plates=plates+1;
            else
                assert(isempty(z.controls) && size(D,1)==1)
                assert(min(y)<1/(k-1)+1e-10)
            end
            e=[abs(z.level-ratio),max(abs(ydb-sol.per_target(:))),...
                abs(min(ydb)-sol.worst),max(abs(10*log10(reach)-ydb)),...
                abs(10*log10(min(other(index)))-z.other),...
                abs(grad-cert.gradient),abs(slack-cert.slack),...
                abs(log(min(y))-cert.last),ce];
            assert(max(e)<1e-7 && all(isfinite(e)))
            if cert.passed,assert(grad<1.0001e-5 && slack<1.0001e-6),end
            items=items+1;passes=passes+double(cert.passed);
            powers=powers+numel(F);directions=directions+k;
            checks=max(checks,e);
        end
    end
end
assert(items>0)
out=struct('states',items,'directions',directions,'echoes',powers,'analytic',plates,...
    'stationary',passes,'max_errors',checks);
end

function [rate,den,S]=simultaneous(F,eta)
S=eta*abs(F).^4;
den=1+(1-eye(size(F,1)))*S;
rate=S./den;
end

function v=uniform(a,b,k)
if k==1,v=(a+b)/2;else,v=linspace(a,b,k);end
end

function p=unit(v)
p=reshape(v,[],2)*[1;1i];
assert(max(abs(abs(p)-1))<1e-10)
end

function D=offsets(m,n)
D=zeros((m-n+1)^2,n*n);
ids=reshape(1:m^2,m,m).';
for i=0:m-n
    for j=0:m-n
        q=ids(i+(1:n),j+(1:n));
        D(i*(m-n+1)+j+1,:)=reshape(q.',1,[]);
    end
end
end

function V=states(p,t,D)
V=repmat(p,1,size(D,1));
for j=1:size(D,1),V(D(j,:),j)=V(D(j,:),j).*t;end
assert(max(abs(abs(V(:))-1))<1e-10)
end

function v=getrow(values,i)
if iscell(values),v=values{i};else,v=values(i);end
end
