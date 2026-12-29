function result=check_chapter(filename)
% MATLAB check of chapter rate summaries and all supplied beam matrices.
x=load(filename);R=x.records;
assert(size(R,2)==21 && all(isfinite(R),'all'));
assert(size(unique(R(:,1:3),'rows'),1)==size(R,1));
assert(all(R(:,4)<=100+1e-5 & R(:,4)>=0));
assert(min(R(:,6:end),[],'all')>=0 && min(R(:,12:end),[],'all')>10^.3-1e-5);
gap=max(abs(sum(log1p(R(:,6:11)),2)/log(2)-R(:,5)));
assert(gap<2e-10);
count=0;gmax=0;err=[0 0 0];nphase=0;
I=unique(R(:,1));
for k=I'
    key=sprintf('case%d',k);
    if ~isfield(x,key),continue;end
    z=x.(key);
    assert(isequal(size(z.D),[6 16]) && isequal(size(z.G),[6 25 16]) && isequal(size(z.P),[10 16]));
    assert(size(z.W,1)==16 && size(z.W,2)==16 && size(z.W,3)==numel(z.ids));
    assert(size(z.X,1)==25 && size(z.X,2)==numel(z.ids) && numel(unique(z.ids))==numel(z.ids));
    for j=1:numel(z.ids)
        q=R(z.ids(j),:);
        assert(q(1)==k);
        a=z.X(:,j);
        if q(2)==2
            assert(all(a==0));
        else
            assert(max(abs(abs(a)-1))<=1e-10);
        end
        W=z.W(:,:,j);
        H=z.D;
        for m=1:25
            H=H+a(m)*reshape(z.G(:,m,:),6,16);
        end
        Y=[H;z.P]*W;
        r=abs(diag(Y)).^2;
        Y(1:17:end)=0;
        v=r./(sum(abs(Y).^2,2)+1);
        p=norm(W,'fro')^2;
        total=sum(log2(1+v(1:6)));
        assert(min(v(7:16))>10^.3-1e-5 && p<=100+1e-5);
        diff=[abs(p-q(4)),abs(total-q(5)),max(abs(v-q(6:end)'))];
        assert(max(diff)<1e-8);
        err=max(err,diff);count=count+1;
        if q(2)==1
            A=eye(16);
            for u=1:10
                h=z.P(u,:);
                A=A-h'*h/(h*h');
            end
            F=H*A;C=H*H';C(1:7:end)=0;
            g=zeros(25,1);
            for m=1:25
                d=1i*a(m)*reshape(z.G(:,m,:),6,16);
                dC=d*H'+H*d';
                g(m)=2*real(sum(conj(F).*(d*A),'all'))-real(sum(conj(C).*dC,'all'));
            end
            residual=norm(g);
            gmax=max(gmax,abs(residual-z.residual(j)));
            assert(abs(residual-z.residual(j))<1e-9);
            assert((residual<=1e-6)==(z.residual(j)<=1e-6));
            nphase=nphase+1;
        end
    end
end
result=struct('first',min(I),'last',max(I),'rows',size(R,1),'states',count,'signal_errors',err,...
    'sum_error',gap,'gradients',nphase,'maximum_gradient_error',gmax);
end
