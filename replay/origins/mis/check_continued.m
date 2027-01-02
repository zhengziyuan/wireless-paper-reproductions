function result=check_continued(folder)
%CHECK_CONTINUED Verify new phase states at their recorded translations.
if nargin==0
    base=fileparts(mfilename('fullpath'));
    result=verify_rows(fullfile(base,'continued'));
    assert(result.winners==376)
    result.curvature=verify_rows(fullfile(base,'curvature'));
else
    result=verify_rows(folder);
end
end
function result=verify_rows(folder)
files=dir(fullfile(folder,'*.json'));peak=zeros(1,4);n=0;winners=0;passes=0;
for j=1:numel(files)
    data=jsondecode(fileread(fullfile(folder,files(j).name)));
    for i=1:numel(data)
        if iscell(data),p=data{i};else,p=data(i);end
        n=n+1;
        a=p.setting;
        m=a.first;h=a.second;k=a.users;
        M=prod(m);N=prod(h);x=p.x(:);
        assert(numel(x)==M+N)
        [c,r]=ndgrid(0:m(2)-1,0:m(1)-1);
        sense=isfield(a,'scene');
        if sense
            t=a.scene;
            assert(isequal(t.ms1,m)&&isequal(t.ms2,h)&&t.Ktheta*t.Kphi==k)
            [az,polar]=ndgrid(span(t.Kphi,0,90),span(t.Ktheta,30,70));
            A=exp(2i*pi/3*sind(polar(:)).*(cosd(az(:))*r(:)'+sind(az(:))*c(:)'));
            if strcmp(p.law,'archive'),level=(.04*.0016)^2/.001;else,level=10^(-73.88/10);end
            eta=level*10^((t.power_dbm-30)/10);
            assert(abs(a.coefficient-eta)<eta*1e-11)
            factor=10/log(10);
        else
            alpha=linspace(-60,60,k)';
            A=exp(1i*pi*sind(45)*(cosd(alpha)*c(:)'+sind(alpha)*r(:)'));
            factor=.01*M^2/k;
        end
        L=1;
        if N>0,L=prod(m-h+1);end
        cells=zeros(N,L);
        if N>0
            matrix=reshape(1:M,m(2),m(1));index=0;
            for dx=0:m(1)-h(1)
                for dy=0:m(2)-h(2)
                    index=index+1;z=matrix(dy+(1:h(2)),dx+(1:h(1)));
                    cells(:,index)=z(:);
                end
            end
        end
        phase=exp(1i*x);V=repmat(phase(1:M),1,L);
        if N>0
            for b=1:L,V(cells(:,b),b)=V(cells(:,b),b).*phase(M+1:end);end
        end
        F=A*V;P=abs(F).^2;
        if sense
            E=eta*P.^2;D=1+(1-eye(k))*E;
            payoff=log(max(E,1e-300)./D);
        else
            payoff=P*(k/M^2);
        end
        s=p.certificate;
        selected=s.schedule(:)+1;
        f=payoff(sub2ind(size(payoff),(1:k)',selected));
        assert(max(abs(f-max(payoff,[],2)))<1e-8)
        G=zeros(k,M+N);
        for z=1:k
            b=selected(z);
            flat=real(1i*(A.*V(:,b).').*conj(F(:,b)));
            if sense
                J=4*eta*P(:,b).*flat;
                g=J(z,:)/E(z,b)-sum(J([1:z-1 z+1:k],:),1)/D(z,b);
            else
                g=flat(z,:)*(2*k/M^2);
            end
            G(z,:)=[g,g(cells(:,b))];
        end
        w=s.multipliers(:);
        assert(min(w)>-1e-12 && abs(sum(w)-1)<1e-9)
        diff=abs([min(f)-p.terminal,min(f)*factor-p.after,norm(w'*G)-s.gradient,w'*(f-min(f))-s.slack]);
        assert(p.after>=p.before-1e-7 && s.passed==(s.gradient<=1e-5 && s.slack<=1e-6))
        peak=max(peak,diff);passes=passes+s.passed;
        winners=winners+startsWith(files(j).name,'ensemble-');
    end
end
assert(n>0 && max(peak)<1e-7)
result=struct('total',n,'winners',winners,'passed',passes,'errors',peak);
end
function a=span(k,start,stop)
if k==1,a=(start+stop)/2;else,a=linspace(start,stop,k);end
end
