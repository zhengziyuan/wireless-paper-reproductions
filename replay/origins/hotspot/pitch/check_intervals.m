function out=check_intervals(folder,first,last)
%CHECK_INTERVALS Verify continuous pitch using fresh phases, eigenvectors and bounds.
% first and last are endpoints on the 25 mm grid, in millimetres.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(folder),folder=here;end
if nargin<2 || isempty(first),first=100;end
if nargin<3 || isempty(last),last=1000;end
assert(100<=first && first<last && last<=1000 && ~mod(first,25) && ~mod(last,25))
in=jsondecode(fileread(fullfile(fileparts(here),'instant-inputs.json')));
layout=one(in.layouts,7);
r=layout.pos_user(1:15,1:2);
H=550000-layout.pos_user(1:15,3);
[o,t]=ndgrid(-1.5:1:1.5);
b=[t(:),o(:)];
nominal=layout.pos_array;
assert(max(abs(nominal(:,1:2)-.2*b),[],'all')<1e-13 && all(nominal(:,3)==550000))
assert(isequal(layout.bore_sight(:),[0;0;-1]))
tau=10^.3; f=tau/(1+tau); slack=1e-9;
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
counts=zeros(1,3);span=counts;segments=0;
position=first; calls=0;
for start=first:25:last-25
    raw=jsondecode(fileread(fullfile(folder,sprintf('cells-%04d.json',start))));
    for k=1:numel(raw)
        u=one(raw,k);
        left=u.left; right=u.right;
        assert(left==position && right>left && right<=start+25)
        position=right;
        kind=find(strcmp(u.status,{'yes','no','unknown'}));
        assert(isscalar(kind))
        counts(kind)=counts(kind)+1;
        span(kind)=span(kind)+right-left;
        if kind==3
            assert(right-left==25/8192 && u.margin==0 && u.chords==0)
            continue
        end
        assert(u.margin>slack && u.chords>0)
        p=u.prices(:);
        assert(numel(p)==15 && all(p>0) && abs(sum(p)-1)<1e-11)
        p=p/sum(p);
        good=kind==1;
        if good
            q=u.shares(:);
            assert(numel(q)==15 && all(q>0) && abs(sum(q)-1)<1e-11)
            q=q/sum(q);
            [h,d]=channel((left+right)/2);
            S=h'*(p.*h)+diag(p.'*d)+eye(16)*.01;
            W=complex(zeros(16,15));
            for j=1:15
                T=h(j,:)'*h(j,:)+diag(d(j,:));
                [B,E]=eig((T+T')/2,(S+S')/2,'chol');
                [~,l]=max(real(diag(E)));
                W(:,j)=sqrt(q(j))*B(:,l)/norm(B(:,l));
            end
            W=W/norm(W,'fro');
            coeff=M.*((1-f)*q+f*(1-q));
        else
            W=[];
            coeff=f*(p.'*M)+p.*M;
        end
        segments=segments+certify(left,right,0,p,good,W,coeff);
    end
    assert(position==start+25)
end
assert(position==last && sum(span)==last-first)
out=struct('first',first,'last',last,'cells',counts,'widths',span,'segments',segments, ...
    'calls',calls,'guard',slack,'max_curvature',max(M));

    function n=certify(lo,hi,depth,prices,yes,beams,coefficient)
        pad=coefficient*((hi-lo)/1000)^2/8+slack;
        if endpoint(lo,prices,yes,beams,pad) && endpoint(hi,prices,yes,beams,pad)
            n=1;
        else
            assert(depth<21,'Interval could not be verified')
            mid=(lo+hi)/2;
            n=certify(lo,mid,depth+1,prices,yes,beams,coefficient)+ ...
              certify(mid,hi,depth+1,prices,yes,beams,coefficient);
        end
    end

    function ok=endpoint(at,prices,yes,beams,pad)
        calls=calls+1;
        [mu,diffuse]=channel(at);
        if yes
            power=abs(mu*beams).^2+diffuse*abs(beams).^2;
            ok=all(diag(power)-f*(.01+sum(power,2))>pad);
        else
            % A Cholesky test checks positivity beyond the interpolation
            % allowance, without computing or trusting stored eigenvalues.
            sumC=mu'*(prices.*mu)+diag(.01+prices.'*diffuse);
            ok=true;
            for ii=1:15
                C=mu(ii,:)'*mu(ii,:)+diag(diffuse(ii,:));
                A=f*sumC-prices(ii)*C-pad(ii)*eye(16);
                [~,flag]=chol((A+A')/2);
                if flag,ok=false;return,end
            end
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
