function out=check_staged(folder,balanced)
% Fixed-phase verification of the alternative first-stage designs.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
if nargin<2,balanced=false;end
if balanced,sub='balanced';else,sub='staged';end
scenes=jsondecode(fileread(fullfile(folder,'scenes.json')));
waves=jsondecode(fileread(fullfile(folder,'steering.json')));
trials=0;S=0;n=0;violation=0;error=0;
for i=0:17
    u=mod(i,6)+1;k=16-u;db=10*floor(i/6);b=10^(db/10);
    if balanced && u<=2,continue;end
    f=fullfile(folder,sub,sprintf('case-%02d.json',i));
    t=jsondecode(fileread(f));
    assert(t.U==u && t.db==db)
    s=scenes(u);a=waves(u);m=s.mu_S_u(:);m0=s.mu_S_0;
    H=cx(a.H);G=cx(a.G);R=cx(a.R);
    methods=fieldnames(t.designs);
    if balanced
        assert(t.balance==u/2 && numel(methods)==2)
    else
        assert(numel(methods)==2+(u>2)+(u==5))
    end
    for method=1:numel(methods)
        d=t.designs.(methods{method});z=d.winner;W=cx(z.beam);
        w=d.trials;
        [~,ix]=max([w.terminal]);r=w(ix);
        assert(numel(w)==50 && ix==z.seed+1 && isequal([w.seed],0:49))
        for run=1:50
            q=w(run);
            assert(abs(q.record(t.keep)-q.terminal)<1e-8 && abs(q.noise(t.keep)-q.unit)<1e-8)
            assert(numel(q.noise)==t.length && min(diff(q.noise))>=-1e-7)
        end
        p=exp(-1i*z.angles(:));
        power=norm(W,'fro')^2;
        guard=Inf;both=[0 0];
        for j=1:16
            h=H(:,j);
            if j<=k
                C=(eye(16)+b*h*h')*m(j)/(1+b);
                target=h'*W(:,j);
                cone=norm([sqrt(2*b)*W(:);sqrt(3)*W(:,j);sqrt((1+b)/m(j))]);
                violation=max([violation,power-25,abs(imag(target)),cone-sqrt(1+2*b)*real(target)]);
            else
                v=sqrt(b/(1+b))*(sqrt(m(j))*h+sqrt(m0*.04*100/101)*(G*(p.*R(:,j))));
                C=v*v'+eye(16)*(m(j)+25*m0*.04)/(1+b)+(.04*m0*b/(101*(1+b)))*(G*G');
            end
            field=real(diag(W'*C*W));signal=field(j);field(j)=0;
            if j<=k
                guard=min(guard,signal/(1+sum(field)));
            else
                both=both+log2(1+signal./(sum(field)+[0 1]));
            end
        end
        error=max([error,abs([both guard]-[r.terminal r.unit r.protected])]);
        n=n+1;trials=trials+50;S=S+50*t.length;
    end
end
assert(n==51-27*balanced && trials==50*n && error<1e-7 && violation<1e-6)
out=struct('states',n,'starts',trials,'steps',S,'error',error,'violation',violation);
end

function a=cx(d)
a=complex(d.real,d.imag);
end
