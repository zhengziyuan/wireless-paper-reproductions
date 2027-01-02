function out=check_communication(folder)
%CHECK_COMMUNICATION Rebuild all stationary and sliding apertures independently.
% Incidence normal to the panel. Angles in degrees. Rows are the sine axis.
if nargin==0,folder=fullfile(fileparts(mfilename('fullpath')),'communications');end
files=dir(fullfile(folder,'*.json'));
items=0;passes=0;tests=0;azimuths=0;worst=zeros(1,8);
for i=1:numel(files)
    block=jsondecode(fileread(fullfile(folder,files(i).name)));
    names=fieldnames(block);
    for j=1:numel(names)
        q=block.(names{j});
        m=q.first(:)'; n=q.second(:)'; k=q.users;
        M=prod(m);N=prod(n);
        phi=unit(q.phi);theta=unit(q.theta);
        assert(numel(phi)==M && numel(theta)==N)
        % The exported arrays are in row-major order.
        [cc,rr]=ndgrid(0:m(2)-1,0:m(1)-1);
        alpha=linspace(-60,60,k)';
        A=exp(1i*pi*sind(45)*(cosd(alpha)*cc(:)'+sind(alpha)*rr(:)'));
        D=placements(m,n);
        lengthD=size(D,1);
        z=repmat(phi,1,lengthD);
        if N>0
            for t=1:lengthD
                cells=D(t,:);
                z(cells,t)=z(cells,t).*theta;
            end
        end
        F=A*z;
        snr=.01*abs(F).^2;
        scores=max(snr,[],2);
        rec=q.certificate;
        ids=1+rec.schedule(:);
        assert(all(ids>=1 & ids<=lengthD))
        selected=sub2ind(size(snr),(1:k)',ids);
        level=k/M^2;
        mult=rec.multipliers(:);
        assert(min(mult)>-1e-12 && abs(sum(mult)-1)<1e-10)
        % Derivative from the individual ray contributions at the stored
        % discrete offsets. The derivative of a common phase must vanish.
        G=zeros(k,M+N);
        for a=1:k
            t=ids(a);
            ray=A(a,:).*z(:,t).';
            g=2*level*real(conj(F(a,t))*1i*ray);
            G(a,:)=[g g(D(t,:))];
        end
        values=snr(selected)*(level/.01);
        normg=norm(mult'*G);
        slack=mult'*(values-min(values));
        e=[abs(min(scores)-q.score),max(abs(scores-q.per_user(:))),...
            max(abs(scores-snr(selected))),abs(min(values)-rec.last),...
            abs(normg-rec.gradient),abs(slack-rec.slack),...
            max(abs(sum(G(:,1:M),2))),max(abs(abs(z(:))-1))];
        assert(max(e)<1e-8 && all(isfinite(e)))
        if rec.passed
            assert(normg<1.0001e-5 && slack<1.0001e-6)
        end
        assert(q.score<=.01*M^2+1e-8 && q.score>=q.screening.best-1e-8)
        tests=tests+numel(snr);
        passes=passes+double(rec.passed);
        items=items+1;
        azimuths=azimuths+k;
        worst=max(worst,e);
    end
end
assert(items>0)
out=struct('items',items,'directions',azimuths,'snr_tests',tests,'stationary',passes,'max_errors',worst);
end

function p=unit(v)
if isempty(v),p=complex(zeros(0,1));return,end
p=reshape(v,[],2)*[1;1i];
assert(max(abs(abs(p)-1))<1e-10)
end

function D=placements(m,n)
if prod(n)==0,D=zeros(1,0);return,end
D=zeros(prod(m-n+1),prod(n));
ids=reshape(1:prod(m),m(2),m(1)).';
h=0;
for i=0:m(1)-n(1)
    for j=0:m(2)-n(2)
        h=h+1;
        q=ids(i+(1:n(1)),j+(1:n(2)));
        D(h,:)=reshape(q.',1,[]);
    end
end
end
