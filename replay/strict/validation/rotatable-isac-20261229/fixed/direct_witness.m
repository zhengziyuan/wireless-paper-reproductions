function report=direct_witness(items)
% Direct terminal checks at both solutions including the utility derivative.
% The four columns per language are channel error, scaled field error,
% relative gradient error and scaled projected-gradient discrepancy.
N=numel(items);assert(N==500 || N==400)
report=zeros(N,9);
for n=1:N
    d=items{n};rho=10;
    if N==400,rho=d.rho;assert(isscalar(rho) && 0<rho && rho<=1000);end
    R=d.shape(1);C=d.shape(2);M=R*C;
    K=size(d.gains,1);
    H=zeros(M,K);
    for u=1:K
        for j=1:2
            v=reshape(d.directions(u,j,:),3,1);
            H(:,u)=H(:,u)+d.gains(u,j)*elem(v,R,C,d.b);
        end
    end
    hdiff=max(abs(H-d.H),[],'all');
    assert(hdiff<1e-11)
    S=zeros(M,66);t=zeros(66,1);
    i=0;
    for a=-180:36:180
        for e=-45:18:45
            i=i+1;
            S(:,i)=elem([cosd(a)*cosd(e);sind(a)*cosd(e);sind(e)],R,C,d.b);
            t(i)=(a>=18&&a<=36&&e>=18&&e<=36)||(a>=126&&a<=144&&e>=0&&e<=18);
        end
    end
    assert(i==66&&sum(t)==2)
    report(n,1)=d.index;
    col=2;
    for s={'python','matlab'}
        field=s{1}; X=d.(field); g=d.([field '_gradient']);
        target=d.([field '_fields']);
        assert(isequal(size(X),[M M+K])&&sum(abs(X).^2,'all')<=d.power+1e-7)
        b=H'*X;
        G=zeros(size(X));sinr=zeros(K,1);
        for u=1:K
            stream=b(u,u);o=b(u,:);o(u)=0;
            J=.001+norm(o)^2;
            sinr(u)=abs(stream)^2/J;
            term=-o*sinr(u);term(u)=stream;
            G=G+H(:,u)*(term/(J+abs(stream)^2));
        end
        rate=sum(log2(1+sinr));
        G=G*(2/log(2));
        p=real(diag(S'*(X*X')*S));
        a=p'*t;f=p'*p;
        assert(a>1e-14&&min(p)>-1e-10)
        amp=f/a;
        nmse=1-a^2/(2*f);
        v=[rate;nmse;amp;rate-rho*nmse;sinr];
        err=max(abs(v-target(:))./max(1,abs(v)));
        % d((rho/2) (p' t)^2/(p' p)), with p=diag(S'XX'S).
        coeff=(a/f)*t-(a/f)^2*p;
        G=G+(2*rho)*(S*diag(coeff)*S')*X;
        gres=norm(G-g,'fro')/max(1,norm(G,'fro'));
        nu=@(grad) max(real(sum(conj(X).*grad,'all'))/norm(X,'fro')^2,0);
        proj=norm(G-nu(G)*X,'fro');
        other=norm(g-nu(g)*X,'fro');
        diff=abs(proj-other)/max(1,proj);
        assert(all(isfinite([err gres diff]))&&max([err gres diff])<1e-7)
        report(n,col:col+3)=[hdiff err gres diff];col=col+4;
    end
end
end

function b=elem(u,R,C,p)
if u(3)<=0
    b=zeros(R*C,1);
else
    x=exp(1i*pi*u(1)*((0:R-1)'-(R-1)/2));
    y=exp(1i*pi*u(2)*((0:C-1)'-(C-1)/2));
    b=sqrt(2*(p+1)*u(3)^p)*kron(y,x);
end
end
