function summary=check_peaks(folder)
%CHECK_PEAKS Rebuild both discrete scans and all active phase derivatives.
% Continuous upper amplitudes come from the independent Python subdivision.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
checks=jsondecode(fileread(fullfile(folder,'enclosures.json')));
memo=jsondecode(fileread(fullfile(folder,'controls.json')));
control=fieldnames(memo);
targets=readtable(fullfile(folder,'targets.csv'),'TextType','string');
totals=readtable(fullfile(folder,'summary.csv'),'TextType','string');
names=fieldnames(checks);trials=numel(names);
for j=1:numel(control)
    checks.(control{j})=memo.(control{j});
    names{end+1}=control{j};
end
[c,r]=ndgrid(0:19,0:19);
[d,b]=ndgrid(0:15,0:15);
[az,pol]=ndgrid([0 45 90],[30 50 70]); az=az(:);pol=pol(:);
eta=10^(-7.388);floorv=1e-12;
assert(height(totals)==numel(names) && height(targets)==9*numel(names))
errors=zeros(1,11);checked=0;powerEvals=0;tight=0;
for n=[60 121]
    [aa,pp]=ndgrid(linspace(0,90,n),linspace(30,70,n));
    angles=[az pol;aa(:) pp(:)];
    grid=basis(angles,r,c);
    for j=1:numel(names)
        verification=checks.(names{j});
        q=jsondecode(fileread(fullfile(folder,verification.filename)));
        saved=targets(strcmp(targets.design,names{j}),:);
        row=totals(strcmp(totals.design,names{j}),:);
        assert(height(saved)==9 && height(row)==1 && isequal(saved.target,(0:8)'))
        assert(all(saved.selected==row.selected) && all(saved.slot==q.point.slots))
        assert(all(saved.azimuth==az) && all(saved.polar==pol))
        assert(all(strcmp(saved.schedule,verification.source)))
        physical=zeros(9,3);
        p=complex(q.phi(:,1),q.phi(:,2));
        u=complex(q.theta(:,1),q.theta(:,2));
        assert(numel(p)==400 && numel(u)==256 && max(abs(abs([p;u])-1))<1e-11)
        if n==60,item=q.point;else,item=q.dense;end
        assert(isequal(item.slots,q.point.slots) && item.grid==n)
        ref_start=memo.(verification.source);
        if j<=trials
            weights=[q.test.active.weight]';values=zeros(size(weights));
            J=zeros(numel(weights),656);extra=zeros(1,656);slackPower=0;
            assert(min(weights)>0 && abs(sum(weights)-1)<1e-9)
            weights=weights/sum(weights);
        end
        for k=1:9
            sid=item.slots(k);
            assert(sid>=0 && sid<=24 && sid==fix(sid) && sid==ref_start.peaks(k).slot)
            ix=1+20*(b(:)+floor(sid/5))+d(:)+mod(sid,5);
            w=p;w(ix)=w(ix).*u;
            allowed=abs(angles(:,1)-az(k))>22.5 | abs(angles(:,2)-pol(k))>10;
            allowed(1:9)=(1:9)~=k;
            echo=eta*abs(grid*w).^4;
            main=echo(k);peak=max(echo(allowed));ratio=main/(peak+floorv);
            errors(1)=max([errors(1),abs(main-item.desired(k)),abs(peak-item.off_axis(k)),...
                max(abs(echo(1:9)-item.target_power(k,:)'))]);
            errors(2)=max(errors(2),abs(ratio-item.ratio(k)));
            if n==60,db=saved.grid_db(k);else,db=saved.dense_db(k);end
            errors(11)=max(errors(11),abs(db-10*log10(ratio)));
            powerEvals=powerEvals+numel(echo);
            if n==121,continue,end
            interference=sum(echo(setdiff(1:9,k)));
            truth=verification.service;
            archived=(0.04*0.0016)^2/0.001*abs(grid(1:9,:)*w).^4;
            alternate=archived(k)/(1+sum(archived(setdiff(1:9,k))));
            physical(k,:)=[main main/(1+interference) alternate];
            residual=[saved.signal(k)-main,saved.interference(k)-interference,saved.noise(k)-1,...
                saved.sinr(k)-physical(k,2),saved.sinr_db(k)-10*log10(physical(k,2)),...
                saved.archive_sinr_db(k)-10*log10(alternate),...
                saved.baseline_signal(k)-ref_start.service.power(k)];
            errors(11)=max(errors(11),max(abs(residual)));
            errors(1)=max(errors(1),abs(alternate-truth.archive_sinr(k)));
            errors(1)=max([errors(1),abs(main-truth.power(k)),...
                abs(interference-truth.interference(k)),abs(main/(1+interference)-truth.sinr(k))]);
            if j<=trials && isfield(q.test,'floor')
                floorInfo=q.test.floor;
                wt=floorInfo.multipliers(k);assert(wt>=0)
                assert(abs(floorInfo.minimum(k)-ref_start.service.power(k))<1e-9)
                cells=grid(k,:).*w.';
                grad=-4*imag(cells/sum(cells));
                extra=extra+wt*[grad grad(ix)];
                delta=log(main/floorInfo.minimum(k));
                assert(delta>=-1e-8 && abs(delta-floorInfo.log_surplus(k))<1e-8)
                slackPower=slackPower+wt*delta;
            end
            record=verification.peaks(k);
            errors(11)=max([errors(11),abs(saved.upper_db(k)-record.upper_db),...
                abs(saved.lower_db(k)-record.lower_db),abs(saved.peak_azimuth(k)-record.angle(1)),...
                abs(saved.peak_polar(k)-record.angle(2))]);
            assert(record.slot==sid && record.target==k-1)
            sample=record.angle(:)';
            valid(sample,az(k),pol(k))
            level=abs(basis(sample,r,c)*w);
            below=10*log10(main/(eta*record.bound^4+floorv));
            above=10*log10(main/(eta*level^4+floorv));
            errors(3)=max([errors(3),abs(level-record.amplitude),...
                abs(below-record.lower_db),abs(above-record.upper_db)]);
            assert(below<=above+1e-10 && above-below<=verification.width+1e-8)
            if j>trials,continue,end
            ids=find([q.test.active.target]==k-1);
            if isempty(ids),continue,end
            rivals=reshape([q.test.active(ids).angles],2,[])';
            valid(rivals,az(k),pol(k))
            E=basis([az(k) pol(k);rivals],r,c).*w.';
            F=sum(E,2);P=abs(F).^2;
            terms=eta*P.^2;
            der=-4*eta*P.*imag(conj(F).*E);
            grad=der(1,:)/terms(1)-der(2:end,:)./(terms(2:end)+floorv);
            J(ids,:)=[grad grad(:,ix)];
            values(ids)=log(terms(1)./(terms(2:end)+floorv));
            expected=[q.test.active(ids).log_ratio]';
            errors(4)=max(errors(4),max(abs(values(ids)-expected)));
            checked=checked+numel(ids);
        end
        if n==121,continue,end
        [minima,where]=min(physical,[],1);
        assert(row.weakest_power_target==where(1)-1 && row.weakest_sinr_target==where(2)-1)
        assert(row.archive_sinr_target==where(3)-1)
        residual=[row.weakest_power-minima(1),row.weakest_sinr_db-10*log10(minima(2)),...
            row.archive_min_sinr_db-10*log10(minima(3)),row.grid_db-min(saved.grid_db),...
            row.dense_db-min(saved.dense_db),row.lower_db-min(saved.lower_db),...
            row.upper_db-min(saved.upper_db)];
        errors(11)=max(errors(11),max(abs(residual)));
        if j>trials,continue,end
        ref=verification.certificate;
        z=norm(weights.'*J+extra);
        if strcmp(q.mode,'grid'),base=q.point.min_db;else,base=verification.lower_db;end
        low=base*log(10)/10;
        slack=weights.'*(values-low)+slackPower;
        multiplier=weights.*exp(-values);
        factor=1/sum(multiplier);
        multiplier=multiplier*factor;
        raw=norm(multiplier.'*(exp(values).*J)+factor*extra);
        rawSlack=multiplier.'*(exp(values)-exp(low))+factor*slackPower;
        errors(5)=max(errors(5),abs(z-ref.gradient));
        errors(6)=max(errors(6),abs(slack-ref.slack));
        errors(7)=max(errors(7),abs(raw-ref.linear_gradient));
        errors(8)=max(errors(8),abs(rawSlack-ref.linear_slack));
        errors(9)=max(errors(9),abs(z-q.test.gradient));
        if ref.log_pass
            assert(z<=1e-5 && slack>=-1e-8 && slack<=1e-6)
        end
        if ref.linear_pass
            assert(raw<1e-5 && rawSlack>=-1e-7 && rawSlack<1e-6)
        end
        if isfield(verification,'standard')
            coarse=verification.standard;
            tight=tight+1;
            assert(verification.lower_db<=coarse.upper_db+1e-9)
            assert(verification.upper_db>=coarse.lower_db-1e-9)
            rawBefore=multiplier.'*(exp(values)-10^(coarse.lower_db/10))+factor*slackPower;
            errors(10)=max(errors(10),abs(rawBefore-coarse.certificate.linear_slack));
            assert(rawSlack<=verification.upper_linear_slack+1e-8)
            assert(slack<=verification.upper_log_slack+1e-10)
            if ref.linear_pass,assert(verification.upper_linear_slack<1e-6),end
            if ref.log_pass,assert(verification.upper_log_slack<1e-6),end
        end
    end
end
assert(max(errors)<1e-7 && checked>0)
fid=fopen(fullfile(folder,'beam-grid.csv'),'r');
assert(fid>0)
finish=onCleanup(@()fclose(fid));
rows=textscan(fid,['%s',repmat('%f',1,64)],'HeaderLines',1,'Delimiter',',','CollectOutput',true);
tag=rows{1}{1};data=rows{2};
assert(isequal(size(data),[9*41 64]) && all(strcmp(rows{1},tag)))
design=checks.(tag);
primary=totals(totals.selected==1 & totals.protected==1 & strcmp(totals.schedule,'sinr851'),:);
assert(height(primary)==1 && strcmp(primary.design,tag))
q=jsondecode(fileread(fullfile(folder,design.filename)));
p=complex(q.phi(:,1),q.phi(:,2));
u=complex(q.theta(:,1),q.theta(:,2));
[aa,pp]=ndgrid(linspace(0,90,61),30:70);
grid=basis([aa(:),pp(:)],r,c);
displayError=0;
for k=1:9
    sid=q.point.slots(k);
    ix=1+20*(b(:)+floor(sid/5))+d(:)+mod(sid,5);
    w=p;w(ix)=w(ix).*u;
    current=data(41*(k-1)+(1:41),:);
    assert(all(current(:,1)==k-1) && all(current(:,2)==sid) && isequal(current(:,3),(30:70)'))
    expected=10*log10(max(1e-300,eta*abs(grid*w).^4)/design.service.power(k));
    discrepancy=abs(reshape(expected,61,41).'-current(:,4:end));
    displayError=max(displayError,max(discrepancy(:)));
end
assert(displayError<1e-6)
summary=struct('designs',numel(names),'trials',trials,'active',checked,'evaluations',powerEvals,...
    'errors',errors,'mapSamples',9*61*41,'mapErrorDb',displayError,'fineCases',tight,...
    'primary',tag,'minimumSignal',primary.weakest_power,'minimumSignalTarget',primary.weakest_power_target,...
    'minimumSinrDb',primary.weakest_sinr_db,'minimumSinrTarget',primary.weakest_sinr_target);
paired=readtable(fullfile(folder,'mesh-contrast.csv'),'TextType','string');
assert(height(paired)==10 && all(strcmp(paired.reference,tag)))
assert(strcmp(paired.scope(1),'weakest') && all(strcmp(paired.scope(2:end),'target')))
assert(isequal(paired.target(2:end),(0:8)') && all(strcmp(paired.trial,paired.trial(1))))
label=paired.trial(1);
a=targets(strcmp(targets.design,tag),:);
b=targets(strcmp(targets.design,label),:);
assert(isequal(a.slot,b.slot) && max(abs(a.baseline_signal-b.baseline_signal))<1e-10)
assert(all(a.selected==1) && all(b.selected==0))
assert(all(b.signal>=a.baseline_signal-1e-8))
before=[a.grid_db,a.dense_db,a.lower_db,a.upper_db];
after=[b.grid_db,b.dense_db,b.lower_db,b.upper_db];
before=[min(before,[],1);before];
after=[min(after,[],1);after];
initial=[paired.initial_grid_db,paired.initial_dense_db,paired.initial_lower_db,paired.initial_upper_db];
final=[paired.final_grid_db,paired.final_dense_db,paired.final_lower_db,paired.final_upper_db];
trial=[paired.grid_change_db,paired.dense_change_db,paired.sector_change_lower_db,paired.sector_change_upper_db];
err=[before-initial,after-final,after-before(:,[1,2,4,3])-trial];
assert(max(abs(err(:)))<1e-8 && trial(1,1)>=-1e-8)
summary.gridControl=char(label);
summary.pairedChange=trial(1,:);
summary.pairedError=max(abs(err(:)));
end

function A=basis(Q,r,c)
A=exp(2i*pi/3*sind(Q(:,2)).*(cosd(Q(:,1))*r(:)'+sind(Q(:,1))*c(:)'));
end

function valid(angles,a,p)
assert(all(angles(:,1)>=-1e-8 & angles(:,1)<=90+1e-8))
assert(all(angles(:,2)>=30-1e-8 & angles(:,2)<=70+1e-8))
assert(all(abs(angles(:,1)-a)>=22.5-1e-8 | abs(angles(:,2)-p)>=10-1e-8))
end
