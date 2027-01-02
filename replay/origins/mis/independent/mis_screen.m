function [short,info]=mis_screen(g,opt)
%MIS_SCREEN Damped torque updates from random and coherent mixtures.
B=opt.block;
stream=RandStream('mt19937ar','Seed',g.seed);
L=g.L;
pool=zeros(g.M+g.N,opt.starts);
scores=zeros(1,opt.starts);
initial=scores;
history=zeros(1,opt.rounds+1);
for a=1:B:opt.starts
    last=min(opt.starts,a+B-1);
    n=last-a+1;
    z=exp(2i*pi*rand(stream,g.M+g.N,n));
    % One quarter starts as a coherent mixture on the stationary aperture.
    jj=1:4:n;
    coeff=exp(2i*pi*rand(stream,L,numel(jj)));
    z(1:g.M,jj)=exp(-1i*angle(g.A.'*coeff));
    if g.N>0
        % Another quarter targets different offsets for different rays.
        jj=2:4:n;
        ids=1+floor(g.D*rand(stream,L,numel(jj)));
        coeff=exp(2i*pi*rand(stream,L,numel(jj)));
        v=pull(g,z(:,jj),ids,coeff);
        z(1:g.M,jj)=exp(-1i*angle(v(1:g.M,:)));
    end
    if a==1
        z(:,1)=[conj(g.A(1,:)).';ones(g.N,1)];
    end
    best=-ones(1,n);
    u=z;
    inertia=zeros(size(z));
    for it=0:opt.rounds
        [f,ids,h]=mis_scan(g,z);
        low=min(f,[],1);
        if it==0
            initial(a:last)=low;
        end
        take=low>best;
        u(:,take)=z(:,take);
        best(take)=low(take);
        history(it+1)=history(it+1)+sum(low.^2);
        if it==opt.rounds,break,end
        width=max(.10,.70*.885^it)*g.M/sqrt(g.K);
        w=max(0,1+(low-f)/width);
        w=w./sqrt(sum(w.^2,1));
        coeff=w.*conj(h)./max(abs(h),1e-14);
        torque=-imag(z.*pull(g,z,ids,coeff));
        inertia=.58*inertia+torque;
        z=z.*exp(1i*(.38-.29*it/opt.rounds)*inertia);
    end
    scores(a:last)=best;
    pool(:,a:last)=u;
end
[~,order]=sort(scores,'descend');
short=pool(:,order(1:opt.top));
prefix=mis_prefix(.01*scores.^2,g.N>0);
info=struct('seed',g.seed,'count',opt.starts,'rounds',opt.rounds,'block',B,...
    'initial_best',max(.01*initial.^2),'best',prefix.prefix_best(end),...
    'prefix_counts',prefix.prefix_counts,'prefix_best',prefix.prefix_best,...
    'prefix_mean',prefix.prefix_mean,'prefix_variance',prefix.prefix_variance,...
    'peak_mean',prefix.peak_mean,'peak_sd',prefix.peak_sd,...
    'median',median(.01*scores.^2),...
    'mean_path',.01*history/opt.starts,'shortlist',order(1:opt.top)-1);
end

function y=pull(g,z,ids,w)
% Adjoint from the chosen fields back to both layers. Indices of a
% single ray are distinct, even when the next ray reuses the same cells.
v=g.A.'*w;
if g.N==0
    y=v;
    return
end
p=z(1:g.M,:);
t=z(g.M+1:end,:);
extra=zeros(size(t));
stride=g.M*(0:size(z,2)-1);
for j=1:g.L
    q=ids(j,:);
    loc=g.cells(:,q)+stride;
    step=g.local(j,:).'*(w(j,:).*g.origin(j,q));
    v(loc)=v(loc)+(t-1).*step;
    extra=extra+p(loc).*step;
end
y=[v;extra];
end
