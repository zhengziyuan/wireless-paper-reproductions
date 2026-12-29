function q=native_example(i)
% Run once from a full checkout. No CVX installation is required for this example.
here=fileparts(mfilename('fullpath'));
original=fullfile(here,'..','..','..','..','strict','hotspot-satcom');
assert(isfile(fullfile(original,'strict_hotspot_core.m')),'Use the whole repository for this example.');
if nargin==0,i=0;end
assert(isscalar(i) && floor(i)==i && i>=0 && i<1000);
previous=path;
leave=onCleanup(@()path(previous));
state=rng;
restore=onCleanup(@()rng(state));
addpath(here,'-begin');addpath(original,'-begin');
cfg=jsondecode(fileread(fullfile(original,'instantaneous_geometry_config.json')));
t=cfg.tuned_not_reported;
assert(t.seed==3309957 && cfg.reported.kappa_satellite_db==20 && cfg.reported.kappa_ground_db==0);
rng(t.seed,'twister');
cursor=jsondecode(fileread(fullfile(here,'twister.json')));
j=find([cursor.index]<=i,1,'last');
s=rng;
assert(isequal(s.State,uint32(cursor(1).state(:))));
s.State=uint32(cursor(j).state(:));
rng(s);
for k=cursor(j).index:i-1
    strict_hotspot_geometry(cfg);
    for h=1:200
        randn(26,1000);
        randn(26,1000);
    end
end
q=chapter_native(cfg,i);
if i+1==cursor(j+1).index
    assert(isequal(q.after,uint32(cursor(j+1).state(:))));
end
base=40*floor(i/40);
saved=jsondecode(fileread(fullfile(here,sprintf('native-%04d.json',base))));
idx=1+i-base;
if iscell(saved),expected=saved{idx};else,expected=saved(idx);end
fprintf('Independent MATLAB stream, realization %d\n',i);
fprintf('Signed differences against the saved bank in bit/s/Hz\n');
tags={'AO','TwoStage','NoRIS','RandRIS'};
for j=1:4
    result=q.(tags{j});
    delta=result.observation(2)-expected.observations(j,2);
    fprintf('%-10s  % .8g    %d updates   stop %d\n',tags{j},delta,numel(result.history)-1,q.stops(j));
end
fprintf('Phase residual %.6g after %d iterations\n',q.phase.residual,numel(q.phase.halvings));
fprintf('AO dual gap maxima %.6g for beams, %.6g for lifted phases\n',max(q.AO.active(:,1)),max(q.AO.phase(:,1)));
end
