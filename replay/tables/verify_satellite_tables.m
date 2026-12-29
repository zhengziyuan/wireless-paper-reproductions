function out=verify_satellite_tables()
% Check retained SI values, the distinct source branches, and the 18 cases.
dir0=fileparts(mfilename('fullpath'));
hdir=fullfile(fileparts(dir0),'strict','hotspot-satcom');
old=path;restore=onCleanup(@()path(old)); %#ok<NASGU>
addpath(hdir,'-begin');
c=jsondecode(fileread(fullfile(hdir,'statistical_final_ieee_defaults_config.json')));
d=jsondecode(fileread(fullfile(dir0,'parameters.json')));
out=check(d,c);
trials={
   'cooperative','geo_power_w',2
   'cooperative','leo_height_m',550
   'cooperative','kappa_ground_db',20
   'cooperative','U',6
   'cooperative','interference_to_noise_db',12.2
   'historical_overrides','nhu_statistical_sinr_db',3
   'historical_overrides','kappa_ground_statistical_db',0
   'hotspot','subsurface_elements',[100;100]
   'hotspot','ris_hu_distance_m',100
   'hotspot','nhu_sinr_db',-3
   'hotspot','power_w',1600
   'cooperative_table_i','U',6
   'cooperative_user_overrides','x4',2
   'reported','kappa_ground_db',20
   'reported','nhu_statistical_sinr_db',-3
};
out.rejections=0;
for j=1:size(trials,1)
    tmp=d;cfg=c;
    group=trials{j,1};key=trials{j,2};value=trials{j,3};
    if strcmp(group,'reported')
        cfg.(group).(key)=value;
    else
        assert(isfield(tmp.(group),key));
        tmp.(group).(key)=value;
    end
    try
        check(tmp,cfg);
    catch err
        if ~strcmp(err.identifier,'Replay:Mismatch')
            fprintf('Unexpected failure for trial %d (%s)\n',j,err.identifier);
            rethrow(err);
        end
        out.rejections=out.rejections+1;
        continue
    end
    error('Unexpected acceptance at trial %d',j);
end
assert(out.rejections==15);
end

function demand(value)
if ~value,error('Replay:Mismatch','Incorrect version, unit, population or setting.');end
end

function z=check(d,c)
a=d.cooperative;b=d.hotspot;h=d.historical_overrides;
demand(c.reported.nhu_statistical_sinr_db==3 && c.reported.kappa_ground_db==0);
demand(h.kappa_ground_statistical_db==20 && h.nhu_statistical_sinr_db==-3);
demand(numel(d.source_rows)==36 && numel(fieldnames(h))==2);
demand(a.U==2 && isequal(d.cooperative_user_overrides,struct('x4',6,'x5',6)));
demand(a.interference_to_noise_db==-12.2 && a.geo_power_w==2000 && a.noise_dbm==-94);
demand(isequal([b.leo_height_m b.power_w b.frequency_hz b.bandwidth_hz],[550e3 100 12e9 200e6]));
fields=fieldnames(b);
for j=1:numel(fields)
    key=fields{j};demand(isequal(b.(key),c.reported.(key)));
end
keys=setdiff(fieldnames(a),{'geo_power_w','geo_longitude_deg','lu_separation_deg','satellite_separation_deg'});
demand(isequal(sort(fieldnames(d.cooperative_table_i)),sort(keys)));
for j=1:numel(keys)
    key=keys{j};demand(isequal(d.cooperative_table_i.(key),a.(key)));
end
b.kappa_ground_statistical_db=h.kappa_ground_statistical_db;
b.nhu_statistical_sinr_db=h.nhu_statistical_sinr_db;
counts=[0 0];numeric=[0 0];bindings=0;
for j=1:36
    row=d.source_rows(j);
    if strcmp(row.paper,'hotspot-satcom')
        q=b;idx=2;unit=d.units.hotspot_satcom;pattern='ESA_pattern_reference';base=674;
    else
        demand(strcmp(row.paper,'cooperative-satcom'));
        q=a;idx=1;unit=d.units.cooperative_satcom;pattern='GT_pattern_reference';base=791;
    end
    demand(row.line==base+counts(idx) && numel(row.row_sha256)==64);
    counts(idx)=counts(idx)+1;
    demand(isempty(row.checks)==strcmp(row.name,pattern));
    if ~isempty(row.checks),numeric(idx)=numeric(idx)+1;end
    for k=1:numel(row.checks)
        term=row.checks(k);key=term.key;
        demand(isnumeric(term.value) && isequal(q.(key),term.value));
        demand(strcmp(term.unit,unit.(key)));
        bindings=bindings+1;
    end
end
demand(isequal(counts,[16 20]) && isequal(numeric,[15 19]) && bindings==39);
settings=zeros(18,5);i=0;
for db=[0 10 20]
    for u=1:6
        [cfg,t]=strict_hotspot_ieee_case_settings(c,u,db);
        rep=cfg.reported;
        demand(rep.U==u && rep.K==16-u && rep.N==rep.J && rep.J==16 && rep.M==25);
        demand(rep.kappa_ground_db==0 && rep.kappa_satellite_db==db && rep.nhu_statistical_sinr_db==3);
        demand(numel(t)==rep.K && all(abs(t-10^.3)<1e-13));
        i=i+1;settings(i,:)=[u rep.K db 10^(db/10) t(1)];
    end
end
z=struct('source_rows',sum(counts),'numeric_rows',sum(numeric),'bindings',bindings, ...
   'external_patterns',2,'settings',settings,'interference_ratio',10^(a.interference_to_noise_db/10), ...
   'noise_W',1e-3*10^(a.noise_dbm/10),'old_target',10^(h.nhu_statistical_sinr_db/10), ...
   'old_ground_factor',10^(h.kappa_ground_statistical_db/10), ...
   'hotspot_thermal_noise_W',1.380649e-23*b.bandwidth_hz*b.temperature_k, ...
   'journal_ground_factor',10^(rep.kappa_ground_db/10),'journal_target',t(1));
end
