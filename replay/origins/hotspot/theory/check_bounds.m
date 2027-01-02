function out=check_bounds(folder)
%CHECK_BOUNDS Reconstruct the single-hotspot channels and test all price chains.
dir=fileparts(mfilename('fullpath'));
if nargin==0 || isempty(folder),folder=fullfile(dir,'bounds');end
root=fileparts(dir);
old=path;clean=onCleanup(@()path(old));
addpath(root,'-begin');
data=jsondecode(fileread(fullfile(root,'instant-inputs.json')));
geom=one(data.layouts,7);
tab=readtable(fullfile(folder,'bounds.csv'));
assert(height(tab)==10)
keys=[0,10,20,500,950];panels={'0db','4a','4b','4b','4b'};
margins=ones(1,4);errors=zeros(1,5);levels=0;cuts=0;
n=0;gamma=0;
for c=1:numel(keys)
    key=keys(c);
    [~,~,~,~,cfg,L]=channel_bank(['physical-' panels{c}],1,0);
    assert(cfg.U==1 && cfg.watts==100 && cfg.M==25 && cfg.ratio==10^(min(20,key)/10))
    tau=.3872622829610595;
    if key>20
        tau=10^.3;
        [L.mean,L.variance]=medium(geom,key);
    end
    h=L.mean;u=L.variance;
    for j=1:15
        C(:,:,j)=h(j,:)'*h(j,:)+diag(u(j,:)); %#ok<AGROW>
    end
    for mode=0:1
        n=n+1;
        if mode
            name='ris';g=L.ground;s=L.diffuse;
        else
            name='direct';g=zeros(1,25);s=0;
        end
        t=jsondecode(fileread(fullfile(folder,sprintf('%s-%d.json',name,key))));
        v=t.design;
        tags=fieldnames(v);
        idx=find(endsWith(tags,'case','IgnoreCase',true));
        assert(isscalar(idx))
        field=tags{idx};
        assert(v.ris==mode && v.(field)==key && tab.ris(n)==mode && tab{n,1}==key)
        G=h(17:41,:);
        D=diag(u(16,:)+(abs(g).^2+s)*u(17:41,:))+s*(G'*G);
        A=h(16,:);
        if mode,A=[A;g(:).*G];end %#ok<AGROW>
        phase=complex(v.phase.real,v.phase.imag);
        W=complex(v.lower_W.real,v.lower_W.imag);
        assert(isequal(size(W),[16 16]) && max(abs(abs(phase)-1))<1e-12)
        power=norm(W,'fro')^2;
        assert(power<100)
        % Channel means, diffuse diagonal, and the non-diagonal ground term.
        q=abs(h(1:15,:)*W).^2+u(1:15,:)*abs(W).^2;
        f=h(16,:)+(g.*phase(:).')*G;
        b=abs(f*W).^2+(u(16,:)+(abs(g).^2+s)*u(17:41,:))*abs(W).^2 ...
            +s*sum(abs(G*W).^2,1);
        q=[q;b]; %#ok<AGROW>
        y=diag(q);q(1:17:end)=0;
        sinr=y./(1+sum(q,2));
        floor=min(sinr(1:15));
        lower=log2(1+sinr(16));
        assert(floor>tau && sinr(16)>0 && abs(tau-tab.target(n))<1e-12)
        if ~mode,assert(numel(t.chain)==1);end
        total=0;
        for k=1:numel(t.chain)
            stage=one(t.chain,k);
            z=stage.prices(:);
            L0=100+2e-7-sum(z);
            S=eye(16)+h(1:15,:)'*(h(1:15,:).*z)+diag(z.'*u(1:15,:));
            assert(all(z>0) && L0>0 && numel(z)==15)
            B=S+L0*D;
            if ~mode,B=B+L0*(A'*A);end
            if k==1,assert(isempty(stage.tests));else,assert(isequal(size(stage.tests),[15,2]));end
            for i=1:15
                H=B-(1+1/(tau-2e-8))*z(i)*C(:,:,i);
                if k==1 || all(stage.tests(i,:)==0)
                    r=margin(H,0);
                else
                    mu=stage.tests(i,1);
                    a=stage.tests(i,2);
                    assert(mode && mu>=0)
                    E=a*eye(26);E(1,1)=E(1,1)-(1-mu+26*a);
                    X=sqrt(L0)*A;Y=sqrt(mu*prev)*A;
                    O=zeros(16);
                    K=[H O X';O R Y';X Y E];
                    r=min(margin(K,1),margin(H,1));
                    total=total+1;
                end
                margins(1)=min(margins(1),r);
            end
            if k<numel(t.chain)
                R=t.threshold*S-L0*D;prev=L0;
                margins(2)=min(margins(2),margin(R,0));
            end
        end
        assert(k==tab.depth(n) && total==tab.conditional(n))
        levels=levels+k;cuts=cuts+total;
        R=t.cap*S-L0*D;X=sqrt(L0)*A;d=t.diagonal(:);
        assert(all(d>0) && sum(d)<1-1e-10 && t.cap>0 && t.threshold>0)
        margins(2)=min(margins(2),margin(R,0));
        margins(3)=min(margins(3),margin([R X';X diag(d)],0));
        margins(4)=min(margins(4),1-sum(d));
        upper=log2(1+max(t.cap,t.threshold));
        assert(upper>=lower)
        gamma=max(gamma,upper-lower);
        errors=max(errors,abs([lower-tab.lower(n),upper-tab.upper(n), ...
            floor-tab.min_protected(n),power-tab.power_W(n),upper-lower-tab.gap(n)]));
    end
end
assert(n==10 && max(errors)<1e-8)
out=struct('records',n,'levels',levels,'conditional',cuts, ...
    'max_gap',gamma,'min_margins',margins,'errors',errors);
end

function r=margin(B,k)
H=(B+B')/2;
for j=1:3
    d=1./sqrt(max(abs(H),[],2));
    H=d.*H.*d.';
end
x=eig((H+H')/2);
r=min(abs(x))/max(abs(x));
assert(sum(x<0)==k && r>1e-14)
end

function a=one(t,i)
if iscell(t),a=t{i};else,a=t(i);end
end

function [m,u]=medium(geom,mm)
x=geom.pos_array;
if mm~=200
    [a,b]=ndgrid(-1.5:1:1.5);
    x(:,1:2)=[b(:),a(:)]*(mm/1000);
end
locations=geom.pos_user;
locations(16,:)=[8000 0 -5];
for j=-2:2
    for k=-2:2
        h=(j+2)*5+(k+3);
        locations(16+h,:)=geom.pos_RIS(:)'+[sqrt(2)*j,1.4*k,sqrt(2)*j];
    end
end
voltage=zeros(41,16);m=complex(voltage);
for j=1:16
    v=locations-x(j,:);
    d=sqrt(sum(v.^2,2));
    z=pi*.5/.025*hypot(v(:,1),v(:,2))./d;
    t=besselj(1,z)./(2*z)+36*besselj(3,z)./z.^3;
    assert(min(t)>0)
    voltage(:,j)=t.*(.025./(4*pi*d))*sqrt(1e5/(1.380649e-23*2e8*235.3));
    m(:,j)=voltage(:,j).*exp((-2i*pi/.025)*d)*sqrt(100/101);
end
u=voltage.^2/101;
end
