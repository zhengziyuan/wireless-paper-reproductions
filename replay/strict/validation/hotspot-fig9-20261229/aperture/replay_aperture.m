function [out,q]=replay_aperture(n,i,original)
% Independent stream with the same generator and full budgets as the bank.
here=fileparts(mfilename('fullpath'));parent=fileparts(here);
chapter=fullfile(fileparts(parent),'hotspot-instantaneous-20261229');
if nargin<3
    original=fullfile(parent,'..','..','..','..','strict','hotspot-satcom');
end
assert(isfile(fullfile(original,'strict_hotspot_core.m')) && ismember(n,4000:4000:28000));
assert(isscalar(i) && floor(i)==i && i>=0 && i<1000);
previous=path;leave=onCleanup(@()path(previous));
state=rng;restore=onCleanup(@()rng(state));
addpath(here,'-begin');addpath(chapter,'-begin');addpath(original,'-end');
cfg=jsondecode(fileread(fullfile(parent,'setup.json')));
cfg.reported.subsurface_element_count=n;
rng(cfg.tuned_not_reported.seed,'twister');
cursor=jsondecode(fileread(fullfile(chapter,'twister.json')));
j=find([cursor.index]<=i,1,'last');
s=rng;
assert(isequal(s.State,uint32(cursor(1).state(:))));
s.State=uint32(cursor(j).state(:));rng(s);
for k=cursor(j).index:i-1
    strict_hotspot_geometry(cfg);
    for h=1:200
        randn(26,1000);
        randn(26,1000);
    end
end
q=aperture_native(cfg,i,true);
if j<numel(cursor) && i+1==cursor(j+1).index
    assert(isequal(q.after,uint32(cursor(j+1).state(:))));
end
record=readmatrix(fullfile(here,sprintf('mt-%d.csv',n)),'NumHeaderLines',1);
assert(record(i+1,1)==i);
rates=[q.AO.observation(2),q.TwoStage.observation(2),q.NoRIS.observation(2),q.RandRIS.observation(2)];
h=q.AO.history;
rates=[rates h(min(end,21)) h(min(end,101))];
stored=record(i+1,2:7);
out=struct('elements',n,'index',i,'fresh',rates,'published',stored,'difference',rates-stored,...
    'stops',[q.local_stops(1:2),q.NoRIS.stop.converged,q.local_stops(3)],...
    'phase_residual',q.phase.residual,'shared',q.shared);
end
