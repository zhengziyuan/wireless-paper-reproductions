function report=check_fixed(folder)
%CHECK_FIXED Confirm physical fields and price upper bounds over the declared spacing ranges.
% The directions use one column per protected user. No retuning is allowed.
here=fileparts(mfilename('fullpath'));
if nargin<1,folder=here;end
in=jsondecode(fileread(fullfile(fileparts(fileparts(here)),'instant-inputs.json')));
layout=one(in.layouts,7);
r=layout.pos_user(1:15,1:2);
H=550000-layout.pos_user(1:15,3);
[o,t]=ndgrid(-1.5:1:1.5);
b=[t(:),o(:)];
nominal=layout.pos_array;
assert(max(abs(nominal(:,1:2)-.2*b),[],'all')<1e-13 && all(nominal(:,3)==550000))
assert(isequal(layout.bore_sight(:),[0;0;-1]))
tau=10^.3; f=tau/(1+tau);
radius=vecnorm(r,2,2);
assert(all(radius>3) && all(H>0))
beta=vecnorm(b,2,2).';
d0=hypot(radius,H);
wave=2*pi/.025;
K=pi*.5/.025;
scale=.025/(4*pi)*sqrt(1e5/(1.380649e-23*235.3*2e8));
% Differentiate z=K*rho/hypot(rho,H) directly. Since
% |A'|<=sqrt(5/32), |A''|<=5/32 by the even second moment,
% we can also tighten the pattern factors independently.
v=(radius+beta).*beta./H;
a=beta.^2./H;
z1=K*beta./H;
z2=K*((beta.^2./(radius-beta))./H+3*v.*beta./H.^2);
assert(max(K*(radius+beta)./H,[],'all')^2<8)
A0=scale./H+zeros(1,16);
g=sqrt(5/32)*z1;
A1=A0.*(v./H+g);
A2=A0.*((a+2*v.^2./H+2*v.*g)./H+(5/32)*z1.^2+sqrt(5/32)*z2);
L1=A1+wave*v.*A0;
L2=A2+2*wave*v.*A1+(wave*a+wave^2*v.^2).*A0;
M=2.000001/101*(100*(vecnorm(A0,2,2).*vecnorm(L2,2,2)+sum(L1.^2,2))+max(A0.*A2+A1.^2,[],2));
assert(all(isfinite(M) & M>0))

ctr=0; spectra=0; nodes=0; verified=0;
worst=zeros(1,4);
other=jsondecode(fileread(fullfile(folder,'controls.json')));
for centre=[500 950]
    items=jsondecode(fileread(fullfile(folder,sprintf('cost-%d.json',centre))));
    for k=1:numel(items)
        current=one(items,k);
        assert(current.c==centre)
        ctr=ctr+1;
        a=one(other.centre,ctr);
        assert(a.c==centre && a.r==current.r)
        if k==1
            assert(a.r==0)
            fixed=beams(current.physical);
        end
        curve(current,current.r);
        checkphysical(current.physical,centre,a.r,beams(current.physical),false)
        checkphysical(a.margin,centre,a.r,fixed,false)
        checkphysical(a.service,centre,a.r,fixed,true)
    end
    radiusfile=jsondecode(fileread(fullfile(folder,sprintf('radius-%d.json',centre))));
    yes=radiusfile.admitted; no=radiusfile.excluded;
    assert(yes.c==centre && no.c==centre && no.r>yes.r && no.r-yes.r<=.0001)
    curve(yes,yes.r)
    curve(no,no.r)
    checkphysical(yes.physical,centre,yes.r,beams(yes.physical),false)
    assert(yes.physical.lower>.01 && no.dual.high<.01)
    verified=verified+1;
end
for k=1:numel(other.ends)
    ex=one(other.ends,k);
    d=ex.price;
    wp=d.shares(:);
    V0=complex(d.V.real,d.V.imag);
    assert(min(wp)>0 && abs(sum(wp)-1)<1e-10 && max(abs(vecnorm(V0)-1))<1e-10)
    W0=V0.*sqrt(wp.');
    checkphysical(ex.interval,ex.c,ex.r,W0,true)
    left=powerrow(ex.c-ex.r,W0,true,zeros(15,1));
    right=powerrow(ex.c+ex.r,W0,true,zeros(15,1));
    assert(min([left;right])>tau && abs(min([left;right])-ex.endpoints)<1e-8)
    assert(ex.interval.sample<tau && ex.excluded.dual.high<.01)
    curve(ex.excluded,ex.r)
    prices=d.prices(:);
    assert(min(prices)>0 && abs(sum(prices)-1)<1e-10)
    assert(min(ex.mix,[],'all')>=0 && max(abs(sum(ex.mix,2)-1))<1e-10)
    first=allprices(prices.*ex.mix(:,1),[(0:14)' (ex.c-ex.r)*ones(15,1)]);
    last=allprices(prices.*ex.mix(:,2),[(0:14)' (ex.c+ex.r)*ones(15,1)]);
    cap=d.upper/(1+d.upper);
    for j=1:15
        matrix=cap*(sum(first+last,3)+eye(16)/100)-(first(:,:,j)+last(:,:,j));
        [~,bad]=chol((matrix+matrix')/2);
        assert(bad==0)
    end
end
for k=1:numel(other.plain)
    ctrl=one(other.plain,k);
    v=allprices(ctrl.weights(:),ctrl.questions);
    for j=1:15
        mat=eye(16)+sum(v,3)-v(:,:,j)/f;
        [~,bad]=chol((mat+mat')/2);
        assert(bad==0)
    end
    if ~isempty(ctrl.state)
        checkphysical(ctrl.state,ctrl.c,ctrl.r,beams(ctrl.state),false)
    end
end
assert(ctr==21 && verified==2 && all(worst<1e-8) && spectra==27)
report=struct('curves',ctr,'transitions',verified,'spectra',spectra,'nodes',nodes,...
              'edge_tests',numel(other.ends),'unnormalized',numel(other.plain),'errors',worst);

    function val=allprices(pr,questions)
        val=complex(zeros(16,16,15));
        assert(numel(pr)==size(questions,1) && min(pr)>=0)
        for ii=1:length(pr)
            stream=questions(ii,1)+1;
            [a0,d0c]=channel(questions(ii,2));
            val(:,:,stream)=val(:,:,stream)+pr(ii)*(a0(stream,:)'*a0(stream,:)+diag(d0c(stream,:)));
        end
    end

    function curve(rec,half)
        ask=rec.dual.questions;
        assert(all(abs(ask(:,2)-rec.c)<=half))
        pr=rec.dual.mix(:);
        assert(abs(sum(pr)-1)<1e-10)
        cov=allprices(pr/sum(pr),ask);
        ceiling=rec.dual.high;
        hi=-inf;
        for jj=1:15
            A=cov(:,:,jj)/f-sum(cov,3);
            A=(A+A')/2;
            [~,bad]=chol(ceiling*eye(16)-A);
            assert(bad==0)
            hi=max(hi,max(real(eig(A))));
        end
        assert(ceiling>hi && ceiling-hi<1e-9)
        worst(1)=max(worst(1),abs(hi+5e-10-ceiling));
        spectra=spectra+1;
    end

    function W=beams(ctrl)
        mat=complex(ctrl.real,ctrl.imag);
        weights=ctrl.powers(:);
        assert(isequal(size(mat),[16 15]) && max(abs(vecnorm(mat)-1))<1e-10)
        assert(min(weights)>0 && abs(sum(weights)-1)<1e-10)
        W=(mat./vecnorm(mat)).*sqrt(weights.'/sum(weights));
    end

    function scores=powerrow(at,W,as_snr,pad)
        [mu0,diff]=channel(at);
        power=abs(mu0*W).^2+diff*abs(W).^2;
        top=diag(power);
        power(1:16:end)=0;
        q=sum(abs(W).^2,1).';
        bottom=sum(power,2);
        if as_snr
            scores=max(0,(top-pad.*q)./(.01+bottom+pad.*(1-q)));
        else
            scores=top/tau-bottom-pad.*(q/tau+1-q);
        end
    end

    function checkphysical(item,mid,half,W,as_snr)
        pts=item.nodes(:);
        assert(pts(1)==mid-half && pts(end)==mid+half && all(diff(pts)>0))
        lengths=[0;diff(pts);0];
        nodes=nodes+numel(pts);
        y=inf; zbest=inf;
        for l=1:numel(pts)
            x=pts(l);
            v=powerrow(x,W,as_snr,zeros(15,1));
            y=min(y,min(v));
            zz=max(lengths(l:l+1));
            corrected=powerrow(x,W,as_snr,M*(zz*.001)^2/8);
            zbest=min(zbest,min(corrected));
        end
        assert(y+1e-10>=zbest)
        % This independently differentiated curvature can be tighter.
        assert(zbest+1e-10>=item.lower)
        worst(2)=max(worst(2),item.lower-zbest);
        if as_snr
            worst(3)=max(worst(3),abs(item.sample-y));
        else
            worst(4)=max(worst(4),abs(item.tested-y));
        end
    end
    function [mu,diffuse]=channel(at)
        offset=(at/1000)*b;
        hor=hypot(r(:,1)-offset(:,1).',r(:,2)-offset(:,2).');
        range=hypot(H,hor);
        z=K*(hor./range);
        field=scale*(besselj(1,z)./(2*z)+36*besselj(3,z)./(z.^3))./range;
        delta=(sum(offset.^2,2).'-2*r*offset.')./(range+d0);
        mu=field.*exp((-1i*wave)*delta)*sqrt(100/101);
        diffuse=field.^2/101;
    end
end

function x=one(u,n)
if iscell(u),x=u{n};else,x=u(n);end
end
