function report=verify_native(paper)
%VERIFY_NATIVE Selected MATLAB replays for each of the six papers.
%   R = verify_native() uses only files inside replay/ and base MATLAB.
%   R = verify_native('hotspot-satcom') runs one paper.
% The results validate numerical records, not agreement with every paper.
% No workspace files are written. No original optimizer is started.
if nargin==0,paper='all';end
ids={'mis-communications','mis-sensing','rotatable-isac','two-timescale-ma',...
     'cooperative-satcom','hotspot-satcom'};
paper=validatestring(paper,[ids {'all'}]);
root=fileparts(mfilename('fullpath'));
base=fullfile(root,'strict','validation');
report=struct('matlab',version,'checked',0,'scope','saved results and selected independent controls');
for k=1:numel(ids)
    if ~strcmp(paper,'all') && ~strcmp(paper,ids{k}),continue;end
    key=strrep(ids{k},'-','_');
    switch k
        case 1
            r=run_here(fullfile(base,'mis-communications-20261229'),'replay_beams');
            assert(r.states==10)
            val=struct('states',r.states,'pattern_values',r.values);
        case 2
            d=fullfile(base,'mis-sensing-closed-20261229');
            v=run_here(fullfile(base,'mis-sensing-fig3-20261229'),'mis_sensing_fields');
            assert(v.x851.inner_misses==0 && v.x3072.caps==1 && v.x5455.caps==1)
            s=run_here(d,'sensing_closed_form');
            available=nnz(cellfun(@(e) strcmp(e.status,'defined'),s.matlab));
            assert(available==90 && numel(s.matlab)==92)
            a=run_here(fullfile(d,'preprint'),'preprint_closed');
            q=run_here(fullfile(d,'preprint'),'preprint_bounds');
            assert(a.count==58 && q.count==212)
            peak=compare_closed(d,s,a);
            val=struct('saved_starts',3,'closed',available,'undefined',92-available,...
                'max_closed_error',peak,'additional_points',a.count,'single_PRI_tested',q.count,'relaxed_bound_excesses',q.excess);
        case 3
            d=fullfile(base,'rotatable-isac-20261229');
            r=run_here(d,'check_isac');
            u=run_here(fullfile(d,'curves'),'isac_linear');
            f=run_here(fullfile(d,'weights'),'check_direct');
            assert(r.available==27 && u.rows==186 && f.states_per_language==5600)
            val=struct('diagnostic_states',r.available,'utility_triples',u.rows,...
                'inconsistent',sum(u.misses),'direct',f);
            sample=run_here(fullfile(root,'origins','isac'),'native_review');
            assert(sample.count==450 && sample.input_rows==1000 && sample.seed_error<1e-10)
            val.array_design=struct('states',sample.count,'draws',sample.input_rows,...
                'largest_error',max(sample.peak),'stream_error',sample.seed_error);
            t=run_here(fullfile(root,'origins','isac-polish'),'review_transfers');
            assert(t.count==16210 && t.stops==15609 && t.states==732)
            val.refined=t;
        case 4
            val=run_here(fullfile(base,'two-timescale-ma-20261229','sets'),'grid_checks');
            assert(val.winner_pairs==5200)
            source=fullfile(root,'origins','ma');
            val.archive=run_here(source,'check_archive');
            val.extensions=run_here(source,'check_extensions');
            val.slow_design=run_here(source,'check_slow_design');
            val.conditional=run_here(source,'check_law');
            assert(val.archive.n==2 && val.extensions.grid_scores==26000)
            assert(val.slow_design.total==10 && val.conditional.scores==24000)
        case 5
            s=run_here(fullfile(base,'cooperative-figures-20261229'),'check_cooperative');
            assert(s.values==2256 && s.historical_bar_readings==36)
            val=struct('per_user_aggregates',s.values,'bar_readings',s.historical_bar_readings,...
                'max_table_gap',s.max_table_discrepancy);
            six=run_here(fullfile(root,'origins','coop'),'check_study');
            assert(six.main.methods==3724 && six.aperture.methods==192 && six.orientation.cases==8)
            val.six_users=six;
            source=fullfile(root,'origins','coop');
            val.signed=run_here(fullfile(source,'updated'),'check_revised',source);
            assert(val.signed.multi.methods==960 && val.signed.single.methods==192)
        case 6
            r=run_here(fullfile(base,'hotspot-fig10-case13-20261229'),'replay_matlab',...
                fullfile(root,'strict','hotspot-satcom'));
            l=run_here(fullfile(base,'hotspot-instantaneous-20261229','factor-ten'),'check_readings');
            assert(r.same_state_checks && numel(r.starts)==6 && l.quantiles==96)
            source=fullfile(root,'origins','hotspot');
            mom=run_here(source,'check_corrected');
            assert(mom.states==165 && mom.trials==165000 && mom.excluded==21)
            direct=run_here(source,'check_direct');
            z=jsondecode(fileread(fullfile(source,'records.json')));
            dx=0;nu=0;
            for i=1:18
                y=get_row(z.controls,i);
                b=direct{i};
                assert(y.db==b.db && y.U==b.U)
                for j=1:b.U
                    t=get_row(y.all,j);
                    dx=max([dx,abs(t.zero-b.table(j,1)),abs(t.rate-b.table(j,2))]);
                    nu=nu+1;
                end
            end
            assert(dx<1e-7 && nu==63)
            val=struct('case13_starts',numel(r.starts),'qt_steps',r.qt_count,...
                'phase_checks',r.phase_endpoints,'quantile_tests',l.quantiles,...
                'reading_checks',l.source_tests,'assignment_overlap',l.intersections,...
                'diagonal_candidates',nu,'direct_score_gap',dx,'receiver_test',mom);
    end
    report.(key)=val;
    report.checked=report.checked+1;
    fprintf('Verified saved results for %s\n',ids{k});
end
assert(report.checked==1+5*strcmp(paper,'all'))
end

function out=run_here(directory,name,extra)
original=path;
reset=onCleanup(@()path(original)); %#ok<NASGU>
if nargin>2,addpath(extra,'-begin');end
addpath(directory,'-begin');
f=which(name);
want=fullfile(directory,[name '.m']);
assert(strcmp(f,want) || (ispc && strcmpi(f,want)),'Another file shadows %s',name)
out=feval(name);
end

function peak=compare_closed(d,s,a)
prev=jsondecode(fileread(fullfile(d,'verification.json')));
pre=jsondecode(fileread(fullfile(d,'preprint','native.json')));
peak=0;
assert(numel(prev.jobs)==92 && numel(pre.records)==58)
for i=1:92
    x=s.matlab{i};y=get_row(prev.jobs,i);
    assert(x.index==i-1 && y.index==i-1 && strcmp(x.status,'defined')==y.defined)
    if y.defined
        assert(numel(y.units)==2)
        for l=1:2
            v=get_row(y.units,l);
            peak=max(peak,outputs(x,v));
        end
    end
end
for i=1:58
    v=get_row(pre.records,i);
    x=a.records{i};
    assert(x.index==i-1 && v.index==i-1)
    peak=max(peak,outputs(x,v));
    peak=max(peak,max(abs(x.gain(:)-v.gain(:))./max(1,abs(v.gain(:)))));
end
assert(isfinite(peak) && peak<1e-7)
end

function peak=outputs(x,y)
assert(isequal(x.choices(:),y.choices(:)))
u=[x.minimum;x.target(:)];v=[y.minimum;y.target(:)];
peak=max(abs(u-v)./max(1,abs(v)));
assert(isfinite(peak) && peak<1e-7)
end

function v=get_row(a,i)
if iscell(a),v=a{i};else,v=a(i);end
end
