function report=replay_mc(firstDir,secondDir,root,saveBlock)
% Test all paired draws for both independently optimized sets of designs.
% Generate shared channels using shared_draws.py. No CVX is needed here.
if nargin<2 || isempty(secondDir),secondDir=firstDir;end
if nargin<3 || isempty(root),root=fileparts(mfilename('fullpath'));end
if nargin<4 || isempty(saveBlock),saveBlock=@(~,~,~)[];end
schemes={'NoRIS','TwoStage','AO'};languages={'python','matlab'};
ref=jsondecode(fileread(fullfile(root,'python','monte_carlo.json')));
W=cell(2,3);phi=cell(2,3);selected=zeros(2,3);rate=zeros(2,3);
for a=1:2
    for s=1:3
        candidates=cell(2,1);scores=zeros(2,1);
        for j=1:2
            p=fullfile(root,languages{a},sprintf('%s-start%d.json',schemes{s},j-1));
            z=jsondecode(fileread(p));
            assert(strcmp(z.scheme,schemes{s}) && z.start_id==j-1 && z.final_state.no_ris==(s==1));
            assert(z.checks.physical_constraint_pass && z.checks.convergence_pass && ...
                z.checks.solver_primal_pass && z.checks.qt_sdr_bound_pass);
            candidates{j}=z.final_state;scores(j)=z.evaluation.hu_sum_rate;
        end
        [rate(a,s),idx]=max(scores);selected(a,s)=idx-1;
        item=candidates{idx};W{a,s}=zget(item.W);
        phi{a,s}=reshape(zget(item.phi),1,25);
        assert(max(abs(abs(phi{a,s}).^2-1))<=1e-12 && isequal(size(W{a,s}),[16,16]));
        assert(sum(abs(W{a,s}(:)).^2)<=100*(1+1e-5));
    end
end
samples=zeros(1000,2,3);received=zeros(16,16,2,3);
for idx=100:100:1000
    d=firstDir;if idx>500,d=secondDir;end
    mat=load(fullfile(d,sprintf('channels-%04d.mat',idx)));
    assert(mat.first==idx-99 && mat.last==idx);
    assert(isequal(size(mat.direct),[1,16,100]) && isequal(size(mat.nhu),[15,16,100]));
    assert(isequal(size(mat.cascade),[1,25,16,100]));
    for n=1:100
        direct=mat.direct(:,:,n);nh=mat.nhu(:,:,n);cascade=mat.cascade(:,:,:,n);
        for a=1:2
            for s=1:3
                hu=direct;
                if s~=1,hu=strict_hotspot_core('effective',direct,cascade,phi{a,s});end
                ev=strict_hotspot_core('evaluate',hu,nh,W{a,s},1);
                samples(idx-100+n,a,s)=ev.hu_sum_rate;
                received(:,:,a,s)=received(:,:,a,s)+abs([hu;nh]*W{a,s}).^2;
            end
        end
    end
    saveBlock(idx,samples(idx-99:idx,:,:),received);
end
assert(all(isfinite(samples(:))) && all(isfinite(received(:))));
maxErr=0;maxRatioErr=0;
for a=1:2
    for s=1:3
        m=received(:,:,a,s)/1000;
        ratio=log2(1+m(1,1)/(1+sum(m(1,2:end))));
        r=samples(:,a,s);
        if a==1
            item=ref.(schemes{s});
            assert(item.selected_id==selected(1,s) && numel(item.samples)==1000);
            gap=max(abs(r-item.samples(:)));maxErr=max(gap,maxErr);
            maxRatioErr=max(maxRatioErr,abs(item.empirical_ratio-ratio));
            assert(gap<=1e-9 && abs(mean(r)-item.sample_mean)<=1e-10 && ...
                abs(std(r)/sqrt(1000)-item.se)<=1e-10 && maxRatioErr<=1e-9);
        else
            native.(schemes{s})=struct('selected_id',selected(2,s),'rate',rate(2,s),'samples',r, ...
                'sample_mean',mean(r),'empirical_ratio',ratio,'se',std(r)/sqrt(1000));
        end
    end
end
report=struct('runtime',version,'realizations',1000,'designs_per_language',3, ...
    'python_sample_count',3000,'python_samples_max_abs',maxErr,'python_ratio_max_abs',maxRatioErr, ...
    'selected_python',selected(1,:),'selected_matlab',selected(2,:),'scheme_order',{schemes}, ...
    'common_channel_arrays',true,'native',native,'paper_pass',false);
end

function z=zget(v)
z=complex(v.real,v.imag);assert(all(isfinite(z(:))));
end
