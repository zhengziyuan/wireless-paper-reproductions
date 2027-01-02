function out=check_diagonal(folder)
% Independently check both winning states for each phase indexing convention.
% Use common LoS inputs. Their geometric reconstruction is in check_corrected.
if nargin==0, folder=fileparts(mfilename('fullpath')); end
scenes=jsondecode(fileread(fullfile(folder,'scenes.json')));
waves=jsondecode(fileread(fullfile(folder,'steering.json')));
peak=0; worst=0; entries=0; trials=0; iterations=0;
for n=0:17
    u=mod(n,6)+1; k=16-u; db=10*floor(n/6); b=10^(db/10);
    q=jsondecode(fileread(fullfile(folder,'diagonal',sprintf('case-%02d.json',n))));
    assert(q.db==db && q.U==u && q.count==50)
    s=scenes(u); a=waves(u); H=cx(a.H); G=cx(a.G); R=cx(a.R);
    m=s.mu_S_u(:); m0=s.mu_S_0;
    for method={'scalar','column'}
        z=q.(method{1}); v=z.trials; y=z.best;
        [~,idx]=max([v.terminal]);
        steps=30+10*floor((u-1)/2);
        assert(numel(v)==50 && idx==y.seed+1 && isequal([v.seed],0:49))
        assert(all([v.steps]==steps) && all([v.max_dual_gap]<1e-6))
        assert(all([v.scalar]==strcmp(method{1},'scalar')))
        assert(all([v.passive_pass]<=steps) && all([v.accepted]<=steps))
        top=v(idx);
        W=cx(y.beam); power=norm(W,'fro')^2;
        % Build the historical stack from channel entries, per beam.
        % Its norm differs from the physical coherent interference.
        protect=zeros(k,1);
        for j=1:k
            h=H(:,j); desired=h'*W(:,j);
            x=sqrt(b)*[conj(h).*W;W];
            right=norm([x(:);sqrt(3)*W(:,j);sqrt((1+b)/m(j))]);
            worst=max([worst,abs(imag(desired)),power-25,right-sqrt(1+2*b)*real(desired)]);
            a1=m(j)/(1+b)*(b*abs(h'*W).^2+sum(abs(W).^2,1));
            protect(j)=a1(j)/(1+sum(a1([1:j-1 j+1:end])));
        end
        old=measure(H,G,R,W,m,m0,b,k,y.entering);
        new=measure(H,G,R,W,m,m0,b,k,y.angles);
        peak=max([peak,abs([old,new,min(protect)]-[top.terminal,top.rate,top.synchronized,top.noise_included,top.protected])]);
        assert(new(1)>=old(1)-1e-8)
        entries=entries+1;trials=trials+numel(v);iterations=iterations+sum([v.steps]);
    end
end
assert(entries==36 && trials==1800 && iterations==72000 && worst<1e-6 && peak<1e-7)
out=struct('max_error',peak,'violation',worst,'states',entries,'trials',trials,'iterations',iterations);
end

function out=measure(H,G,R,W,m,m0,b,k,theta)
out=zeros(1,2);
for i=k+1:16
    h=H(:,i); p=exp(1i*theta(:));
    v=sqrt(.04*100/101)*diag(conj(p))*R(:,i);
    direct=sqrt(m(i)*b/(1+b))*h;
    joint=sqrt(m0*b/(1+b))*G*v;
    C=(m(i)+25*.04*m0)/(1+b)*eye(16)+.04*m0*b/((1+b)*101)*(G*G');
    C=C+direct*direct'+joint*joint'+direct*joint'+joint*direct';
    L=chol((C+C')/2);
    total=sum(abs(L*W).^2,1);
    out=out+log2(1+total(i)./([0 1]+sum(total([1:i-1 i+1:end]))));
end
end

function a=cx(d)
a=complex(d.real,d.imag);
end
