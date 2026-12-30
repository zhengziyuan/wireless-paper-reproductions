function out=position_example(file,src)
% Recalculate the stored rates and redesign all positive user error levels.
here=fileparts(mfilename('fullpath'));
root=fileparts(fileparts(fileparts(fileparts(fileparts(here)))));
if nargin==1,src=fullfile(root,'strict','two-timescale-ma');end
prior=path;cleanup=onCleanup(@()path(prior));addpath(src,'-end');
cfg=jsondecode(fileread(fullfile(src,'configs','full-ao10000-fig03-18-v2.json')));
q=jsondecode(fileread(file));N=q.job.N;
assert(isequal(size(q.positions),[50 2 N 2]) && numel(q.estimated)==50);
[~,s]=displacement_samples(q.job,q.nominal,q.offsets);
out=struct('N',N,'geometry',q.g,'antenna_max',max(abs(s.mean-q.shifted_means),[],'all'),...
    'user_max',0,'fresh_rate_max',0,'fresh_position_max',0,'sweeps',zeros(50,2));
assert(out.antenna_max<1e-8);
names={'MRT','ZF'};
for j=1:2
    mode=names{j};
    designs=user_arrays(N,q.estimated,cfg,mode);
    for i=1:50
        t=designs{i};
        d=diff(t.objective)./abs(t.objective(1:end-1));
        assert(t.converged && t.sweeps<=10000 && all(d(1:end-1)>=5e-5) && d(end)<5e-5);
        assert(t.gap_ratio<=1 && t.primal_ratio<=1 && min(t.min_increment,t.min_slack)>=-1e-6);
        out.sweeps(i,j)=t.sweeps;
        earlier=reshape(q.positions(i,j,:,:),N,2);
        r=user_receiver(q.job,earlier,mode);
        out.user_max=max(out.user_max,abs(mean(r)-q.user_means(i,j)));
        x=t.positions(:,:,end);
        rates=user_receiver(q.job,x,mode);
        out.fresh_position_max=max(out.fresh_position_max,max(abs(x-earlier),[],'all'));
        out.fresh_rate_max=max(out.fresh_rate_max,abs(mean(rates)-q.user_means(i,j)));
    end
end
assert(out.user_max<1e-8);
end
