function result=check_ensemble(folder)
%CHECK_ENSEMBLE Independent initial states, scheduled echoes and KKT tests.
if ~nargin,folder=fullfile(fileparts(mfilename('fullpath')),'ensemble');end
files=dir(fullfile(folder,'batch-*.json'));
[az,pol]=ndgrid([0 45 90],[30 50 70]);
[r,c]=ndgrid(0:19,0:19);
A=exp((2i*pi/3)*(sind(pol(:)).*cosd(az(:))*c(:)' + sind(pol(:)).*sind(az(:))*r(:)'));
first=reshape(1:400,20,20).';
slots=zeros(256,25);
for j=1:25
    x=floor((j-1)/5); y=mod(j-1,5);
    part=first(x+(1:16),y+(1:16));
    slots(:,j)=reshape(part.',[],1);
end
ref=[10^(-73.88/10) (.04*.0016)^2/.001];
labels={'single','archive'};
counts=zeros(2,4);
largest=zeros(1,5);
current=0; groups=0; seed=241219071;
for fi=1:numel(files)
    states=jsondecode(fileread(fullfile(files(fi).folder,files(fi).name)));
    assert(mod(numel(states),2)==0)
    for ii=1:2:numel(states)
        sample=states(ii);
        n=sample.stop-current;
        assert(n==32 || (n==16 && sample.stop==6000))
        start=zeros(n,2);
        for j=1:n
            % Generate the whole portable sequence serially. All products
            % are exact integers smaller than 2^53.
            x=zeros(881,1);
            for v=1:numel(x)
                seed=mod(seed*16807,2147483647);
                x(v)=seed;
            end
            F=A*surface(2*pi*(x(226:end)/2147483647),slots);
            for mode=1:2
                sinr=ratios(F,ref(mode));
                start(j,mode)=log(min(max(sinr,[],2)));
            end
        end
        for mode=1:2
            p=states(ii+mode-1);
            assert(p.first==current && p.stop==current+n && p.inner==8 && p.outer==30)
            assert(strcmp(p.law,labels{mode}))
            t=p.raw;
            assert(isequal(size(t),[n 14]) && all(isfinite(t(:))))
            assert(isequal(t(:,1),(current:current+n-1)'))
            f1=t(:,14)<=1e-6 & t(:,11)<=1e-6 & t(:,12)<=1e-5;
            f2=t(:,12)<=1e-5 & t(:,13)<=1e-6;
            assert(sum(f1)==p.outer_stop && sum(f2)==p.final_stationary)
            assert(all(t(:,4)+1e-8>=max(t(:,2:3),[],2)))
            [level,winner]=max(t(:,4));
            assert(p.winner==current+winner-1 && abs(level-p.peak)<1e-9)
            meanerr=max(abs(mean(t(:,[3 14 4 10 11 12 13]),1)-p.average(end,[1 3 4 5 6 7 8])));
            largest(1:2)=max(largest(1:2),[max(abs(t(:,2)-start(:,mode))) meanerr]);
            for endpoint=1:2
                if endpoint==1
                    angles=p.phases;
                    cert=p.best_certificate;
                    selected=cert.schedule(:)+1;
                    weights=cert.multipliers(:);
                    actual=t(winner,4);
                else
                    angles=p.last;
                    cert=p.end_certificate;
                    selected=cert.scheduled(:)+1;
                    weights=cert.weights(:);
                    actual=t(winner,3);
                end
                assert(min(weights)>=-1e-12 && abs(sum(weights)-1)<1e-8)
                V=surface(angles(:),slots); F=A*V;
                [sinr,signal,den]=ratios(F,ref(mode));
                values=log(sinr(sub2ind(size(sinr),(1:9)',selected)));
                assert(max(abs(values-log(max(sinr,[],2))))<1e-8)
                jac=zeros(9,656);
                for k=1:9
                    pos=selected(k);
                    wave=F(:,pos);
                    scattered=(A.*V(:,pos).').*conj(wave);
                    S=4*ref(mode)*(abs(wave).^2).*real(1i*scattered);
                    g=S(k,:)/signal(k,pos)-sum(S([1:k-1 k+1:9],:),1)/den(k,pos);
                    jac(k,:)=[g g(slots(:,pos))];
                end
                g=norm(weights'*jac);
                e=weights'*(values-min(values));
                largest(3:5)=max(largest(3:5),abs([min(values)-actual g-cert.gradient e-cert.slack]));
            end
            counts(mode,:)=counts(mode,:)+[n sum(f1) sum(f2) 2];
        end
        current=current+n;
        groups=groups+1;
    end
end
assert(groups==188 && current==6000 && max(largest)<1e-7)
result=struct('groups',groups,'trials',sum(counts(:,1)),'outer',counts(:,2)',...
              'stationary',counts(:,3)','designs',sum(counts(:,4)),...
              'max_errors',largest,'random_draws',current*881);
end

function V=surface(x,slots)
assert(numel(x)==656)
a=exp(1i*x(1:400));b=exp(1i*x(401:end));
V=repmat(a,1,25);
for j=1:25
    ids=slots(:,j);
    V(ids,j)=a(ids).*b;
end
end

function [y,s,d]=ratios(F,v)
s=v*abs(F).^4;
d=1+(1-eye(9))*s;
y=s./d;
end
