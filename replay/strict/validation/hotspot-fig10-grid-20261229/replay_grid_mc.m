function report=replay_grid_mc(f,results,firstDir,secondDir,saveBlock)
% Independent MATLAB evaluation on the same realized channel matrices.
% Generate common primitive draws once per U with shared_normals.py.
if nargin<4 || isempty(secondDir),secondDir=firstDir;end
if nargin<5,saveBlock=@(~,~,~)[];end
languages={'python','matlab'};names={'NoRIS','TwoStage','AO'};
U=f.U;K=f.K;
[~,x]=fig10_shared_inputs(f);
selected=nan(2,3);objective=nan(2,3);
W=cell(2,3);ph=cell(2,3);
for a=1:2
    sub=results.(languages{a});
    rows=sub.records;
    assert(numel(rows)==3*(U+1));
    for s=1:3
        best=-Inf;
        for k=0:U
            idx=(s-1)*(U+1)+k+1;
            if iscell(rows),item=rows{idx};else,item=rows(idx);end
            assert(item.start_id==k && strcmp(item.scheme,names{s}));
            ok=item.checks;
            if ok.physical_constraint_pass && ok.convergence_pass && ok.solver_primal_pass && ok.qt_sdr_bound_pass
                if item.value>best
                    best=item.value;selected(a,s)=k;
                    W{a,s}=unpack(item.state.W);ph{a,s}=reshape(unpack(item.state.phi),1,25);
                    assert(item.state.no_ris==(s==1));
                end
            end
        end
        assert(isfinite(best) && selected(a,s)==sub.chosen.(names{s}),'Check missing design');
        assert(isequal(size(W{a,s}),[16,16]) && max(abs(abs(ph{a,s}).^2-1))<=1e-12);
        objective(a,s)=best;
    end
end
samples=zeros(1000,2,3);acc=zeros(16,16,2,3);
for k=100:100:1000
    here=firstDir;if k>500,here=secondDir;end
    part=load(fullfile(here,sprintf('u%d-normal-%04d.mat',U,k)));
    assert(part.first==k-99 && part.last==k && part.users==U);
    assert(isequal(size(part.direct),[U,16,100]) && isequal(size(part.matrix),[25,16,100]) && ...
        isequal(size(part.nhu),[K,16,100]) && isequal(size(part.ground),[U,25,100]));
    for j=1:100
        d=x.direct_mean+sqrt(x.direct_variance).*part.direct(:,:,j);
        n=x.nhu_mean+sqrt(x.nhu_variance).*part.nhu(:,:,j);
        G=x.matrix_mean+sqrt(x.matrix_variance).*part.matrix(:,:,j);
        r=x.ground_mean+sqrt(x.ground_variance).*part.ground(:,:,j);
        R=reshape(r,U,25,1).*reshape(G,1,25,16);
        for a=1:2
            for s=1:3
                h=d;
                if s>1,h=strict_hotspot_core('effective',d,R,ph{a,s});end
                e=strict_hotspot_core('evaluate',h,n,W{a,s},1);
                samples(k-100+j,a,s)=e.hu_sum_rate;
                acc(:,:,a,s)=acc(:,:,a,s)+abs([h;n]*W{a,s}).^2;
            end
        end
    end
    saveBlock(k,samples(k-99:k,:,:),acc);
end
assert(all(isfinite(samples(:))) && all(isfinite(acc(:))));
report=struct('U',U,'satellite_db',f.satellite_db,'runtime',version,'count',1000, ...
    'paper_pass',false,'paired_across_languages',true);
for a=1:2
    for s=1:3
        m=acc(:,:,a,s)/1000;signal=diag(m);
        m(1:17:end)=0;
        estimate=sum(log2(1+signal(1:U)./(1+sum(m(1:U,:),2))));
        v=samples(:,a,s);
        report.(languages{a}).(names{s})=struct('selected_id',selected(a,s),'rate',objective(a,s), ...
            'sample_mean',mean(v),'empirical_ratio',estimate,'se',std(v)/sqrt(1000),'samples',v);
    end
end
end
function a=unpack(v)
a=complex(v.real,v.imag);assert(all(isfinite(a(:))));
end
