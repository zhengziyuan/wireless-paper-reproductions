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
            src=fullfile(root,'origins','mis');
            val.links=run_here(src,'check_communication');
            val.independent=run_here(fullfile(src,'independent'),'check_independent',src);
            val.exact=run_here(src,'check_two_rays');
            val.prices=run_here(src,'check_static');
            val.travel=run_here(fullfile(src,'travel'),'check_route');
            assert(val.travel.optima==4266)
            val.limited=run_here(fullfile(src,'travel','joint'),'check_visits');
            assert(val.limited.cases==705 && val.limited.controls==2115 && val.limited.accepted==2100)
            folder=fullfile(src,'travel','joint');
            val.limited_final=run_here(folder,'check_visits',[],[],fullfile(folder,'expanded.json'));
            assert(val.limited_final.accepted==2115 && val.limited_final.improved==4)
            val.relaxed=run_here(src,'check_probability');
            assert(val.links.items==930 && val.independent.items==859 && val.relaxed.starts==1000 && val.exact.cases==14 && val.prices.cases==127)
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
            src=fullfile(root,'origins','mis');
            val.echo=run_here(src,'check_echo');
            val.incidence=run_here(fullfile(src,'illumination'),'check_illumination');
            assert(val.incidence.electronic==810 && val.incidence.spherical_ris==540)
            assert(val.incidence.movable==48 && val.incidence.spherical_mis==48)
            val.history=run_here(src,'check_ensemble');
            val.allstarts=run_here(fullfile(src,'allstarts'),'check_all');
            val.extension=run_here(src,'check_continued');
            val.power=run_here(src,'check_power');
            val.reflectors=run_here(src,'check_ris');
            val.grid=run_here(src,'check_contrast');
            val.sector=run_here(src,'check_sector');
            val.angles=run_here(fullfile(src,'peaks'),'check_peaks');
            val.stationary=run_here(fullfile(src,'peaks'),'check_local');
            val.shift=run_here(fullfile(src,'sensing-theory'),'check_offset');
            assert(val.shift.records==592)
            assert(val.echo.states==300 && val.history.trials==12000 && val.grid.designs==5 && val.allstarts.trials==12000)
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
            val.joint=run_here(fullfile(root,'origins','isac-kkt'),'review_joint');
            val.service=run_here(fullfile(root,'origins','isac-kkt','service'),'check_service');
            val.nested=run_here(fullfile(root,'origins','isac-kkt','service'),'check_service',[],true);
            val.margins=run_here(fullfile(root,'origins','isac-kkt','service'),'check_service',[],2);
            assert(val.margins.cases==400)
            val.sectors=run_here(fullfile(root,'origins','isac-kkt','sector'),'check_solid');
            assert(val.nested.cases==400 && val.sectors.designs==1200 && val.sectors.integrated==12)
            val.intervals=run_here(fullfile(root,'origins','isac-kkt','sector'),'check_interval');
            assert(val.intervals.designs==600 && val.intervals.integrated==6)
            val.extra_search=run_here(fullfile(root,'origins','isac-kkt','extension'),'check_extension');
            assert(val.extra_search.states==490 && val.extra_search.passed==77)
            assert(val.extra_search.alternatives.states==79 && val.extra_search.alternatives.passed==8)
            extra=fullfile(root,'origins','isac-kkt','receiving');
            val.coupled_angles=run_here(fullfile(extra,'coupled'),'short_native');
            assert(val.coupled_angles.keys==28)
            val.bridge=run_here(fullfile(root,'origins','isac-kkt','bridge'),'check_bridge');
            assert(val.bridge.terminals==3600 && val.bridge.restartTerminals==2400)
            assert(val.bridge.twoActive==185 && val.bridge.floorAbove==185 && val.bridge.floorDisagree==0)
            val.bridge_follow=run_here(fullfile(root,'origins','isac-kkt','bridge','continuation'),'check_follow');
            assert(val.bridge_follow.count==18000 && val.bridge_follow.selected==220)
            assert(val.bridge_follow.probePairs==660)
            val.receiving=run_here(extra,'check_receivers');
            val.exchange=run_here(extra,'check_exchange');
            assert(val.receiving.pairs==1831 && val.receiving.states==3662)
            assert(val.exchange.candidates==2076 && val.exchange.offers==115638)
            iterative=fullfile(extra,'rounds');
            counts=jsondecode(fileread(fullfile(iterative,'assessment.json')));
            for index=1:counts.rounds
                val.repeated(index)=run_here(iterative,'check_round',[],index);
            end
            assert(numel(val.repeated)==counts.rounds && sum([val.repeated.cases])>=1)
            angles=fullfile(extra,'corners');
            val.visibility=run_here(angles,'check_angles',[],angles,false);
            val.boundary=run_here(angles,'check_angles',[],angles,true);
            assert(val.visibility.cases==63 && val.boundary.cases==14)
            finaldir=fullfile(extra,'final');
            stamps=jsondecode(fileread(fullfile(finaldir,'assessment.json')));
            for index=1:stamps.rounds
                val.combined(index)=run_here(iterative,'check_round',[],index,finaldir);
            end
            assert(numel(val.combined)==stamps.rounds && sum([val.combined.cases])>=1)
            val.commands=run_here(fullfile(root,'origins','isac-kkt','commands'),'check_lattice');
            assert(val.commands.draws==800)
            assert(val.joint.choices==39000 && val.joint.witnesses==1170 && val.service.cases==400)
        case 4
            val=run_here(fullfile(base,'two-timescale-ma-20261229','sets'),'grid_checks');
            assert(val.winner_pairs==5200)
            source=fullfile(root,'origins','ma');
            val.archive=run_here(source,'check_archive');
            val.extensions=run_here(source,'check_extensions');
            val.slow_design=run_here(source,'check_slow_design');
            val.conditional=run_here(source,'check_law');
            val.loading=run_here(source,'check_loading');
            val.positions=run_here(fullfile(source,'controls'),'check_pairs');
            assert(val.positions.cases==61 && val.positions.states==61000)
            val.fresh=run_here(fullfile(source,'robust'),'check_coupled');
            assert(val.fresh.cases==61 && val.fresh.states==6100)
            invpath=fullfile(source,'inverse');
            val.equal_rate=run_here(invpath,'check_average');
            val.initialization=run_here(invpath,'check_average',[],0:10,50,source,true);
            assert(val.equal_rate.designs==2750 && val.initialization.designs==1650)
            val.multistart=run_here(invpath,'check_multistart',[],[0 25 50 75],true,source);
            assert(val.multistart.retained==88 && val.multistart.screened==2816)
            archive=fullfile(invpath,'aperture');
            val.aperture=run_here(archive,'check_design',[],0,1);
            assert(val.aperture.cases==11 && val.aperture.masks==352)
            assert(val.loading.trials==24000 && val.loading.missed==0)
            assert(val.archive.n==2 && val.extensions.grid_scores==26000)
            grid=fullfile(source,'fullgrid');
            val.four=run_here(grid,'portable_fullgrid',source,4);
            val.six=run_here(grid,'portable_fullgrid',source,6);
            assert(val.four.matched==16000 && val.six.matched==10000)
            assert(isequal(val.four.points,3:18) && isequal(val.six.points,3:12))
            local=fullfile(source,'restart');
            val.start4=run_here(local,'check_restart',source,4);
            val.start6=run_here(local,'check_restart',source,6);
            assert(val.start4.MRT.evaluated==16000 && val.start4.ZF.evaluated==16000)
            assert(val.start6.MRT.evaluated==16000 && val.start6.ZF.evaluated==16000)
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
            wave=fullfile(source,'propagation');
            val.propagation=run_here(wave,'check_wave',source);
            val.scalar=run_here(wave,'check_wave',source,[],'scalar');
            val.center=run_here(wave,'check_wave',source,[],'center');
            assert(val.propagation.endpoints==1152 && val.scalar.endpoints==1152 && val.center.endpoints==1152)
            assert(val.signed.multi.methods==960 && val.signed.single.methods==192)
            pol=fullfile(source,'polish');
            val.polish=run_here(pol,'check_polish',source);
            val.matched=run_here(pol,'check_polish',source,[],[],fullfile(pol,'wave-inputs.json'));
            assert(val.polish.settings==24 && val.polish.paths==152 && val.polish.endpoints==304)
            assert(val.matched.same_input.disagreements==0 && val.matched.winners==72)
            for mountProfile={'front','rotated','tilted','narrow'}
                val.mount.(mountProfile{1})=run_here(fullfile(source,'mount'),'check_mount',source,mountProfile{1});
                assert(val.mount.(mountProfile{1}).endpoints==384)
            end
            val.mount.guarded=run_here(fullfile(source,'mount'),'check_mount',source,'guarded');
            assert(val.mount.guarded.cases==4 && val.mount.guarded.endpoints==8)
            exact=fullfile(source,'spherical');
            val.spherical.multi=run_here(exact,'check_exact',source,'multi');
            val.spherical.single=run_here(exact,'check_exact',source,'single');
            assert(val.spherical.multi.cases==120 && val.spherical.single.cases==96)
            assert(val.spherical.multi.endpoints==960 && val.spherical.single.endpoints==192)
            common=fullfile(exact,'pool');
            val.pooled.multi=run_here(exact,'check_exact',source,'multi',common);
            val.pooled.single=run_here(exact,'check_exact',source,'single',common);
            assert(val.pooled.multi.endpoints+val.pooled.single.endpoints==1152)
            val.pooled.matched=run_here(exact,'check_exact',source,'matched');
            assert(val.pooled.matched.endpoints==480)
            val.ap_global=run_here(fullfile(common,'finish','global'),'check_global',source);
            assert(val.ap_global.total==216)
            val.mr_signs=run_here(fullfile(common,'finish','matching-bound'),'check_refined');
            assert(val.mr_signs.controls>0 && val.mr_signs.price_checks>0)
            val.mr_stops=run_here(fullfile(common,'finish','matching-bound','continuation'),'check_sign_resume');
            assert(val.mr_stops.settings==120 && val.mr_stops.controls==492)
            assert(isequal(val.mr_stops.counts(:,1),[360;46]) && all(val.mr_stops.counts(:,5)==0))
            val.elevated=run_here(fullfile(source,'elevated'),'check_heights',source);
            assert(val.elevated.A.endpoints==384 && val.elevated.B.endpoints==384)
            assert(val.elevated.B.intermediate_policies==2)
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
            val.diagonal=run_here(source,'check_diagonal');
            val.staged=run_here(source,'check_staged');
            val.means=run_here(source,'check_staged',source,source,true);
            val.limits=run_here(source,'check_frontier');
            val.groups=run_here(source,'check_groups');
            val.recovered=run_here(source,'check_channels');
            val.physical=run_here(source,'check_transfer');
            val.statistical=run_here(source,'check_shared');
            val.frames=run_here(source,'check_shared',source,[],true);
            val.footprint=run_here(source,'check_focused');
            val.geometry=run_here(source,'check_geometry');
            val.outage=run_here(source,'check_protected_cdf');
            val.tail=run_here(source,'check_tail');
            val.risk=run_here(source,'check_tail',source,[],true);
            val.orthogonal=run_here(fullfile(source,'orthogonal'),'check_orthogonal',source);
            val.nullspace=run_here(fullfile(source,'nullspace'),'check_hotspot_null',source);
            val.rounding=run_here(fullfile(source,'rounding'),'check_rounding',source);
            val.gates=run_here(fullfile(source,'qrcontrast'),'check_qrcontrast',source);
            val.minimum=run_here(fullfile(source,'minimum'),'check_minimum',source);
            val.cells=run_here(fullfile(source,'apertures'),'check_cells',source);
            val.branches=run_here(fullfile(source,'branches'),'check_search',source);
            assert(val.branches.pairs==16 && val.branches.states==224)
            val.refinement=run_here(fullfile(source,'refinement'),'check_extra',source);
            val.pitch=run_here(fullfile(source,'pitch'),'check_pitch',source);
            val.continuous=run_here(fullfile(source,'pitch'),'check_intervals',source);
            assert(val.pitch.pitches==37 && sum(val.continuous.cells)==136)
            val.fixed_pitch=run_here(fullfile(source,'pitch','static'),'check_fixed');
            assert(val.fixed_pitch.curves==21 && val.fixed_pitch.transitions==2)
            val.fair=run_here(fullfile(source,'fairness'),'check_fairness',source);
            assert(val.fair.slots==29 && val.fair.brackets==27)
            val.menu=run_here(fullfile(source,'fairness'),'check_menu',source);
            assert(val.menu.groups==567 && val.menu.subsets==511 && val.menu.prices==101)
            val.one=run_here(fullfile(source,'theory'),'check_bounds',source);
            assert(val.one.records==10 && val.one.max_gap<.000251)
            val.continued=run_here(fullfile(source,'continuation'),'check_follow',source);
            assert(val.gates.draws==1000 && val.minimum.draws==4000 && val.cells.draws==28000 && val.continued.draws==13666)
            assert(val.recovered.groups==38 && val.physical.profiles==48)
            assert(val.statistical.states==57 && val.frames.states==117 && val.footprint.designs==54)
            assert(val.geometry.controls==8 && val.limits.intervals==90 && val.orthogonal.states==76)
            assert(val.rounding.draws==1000 && val.nullspace.cases==35)
    end
    report.(key)=val;
    report.checked=report.checked+1;
    fprintf('Verified saved results for %s\n',ids{k});
end
assert(report.checked==1+5*strcmp(paper,'all'))
end

function out=run_here(directory,name,extra,varargin)
original=path;
reset=onCleanup(@()path(original)); %#ok<NASGU>
if nargin>2 && ~isempty(extra),addpath(extra,'-begin');end
addpath(directory,'-begin');
f=which(name);
want=fullfile(directory,[name '.m']);
assert(strcmp(f,want) || (ispc && strcmpi(f,want)),'Another file shadows %s',name)
out=feval(name,varargin{:});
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
