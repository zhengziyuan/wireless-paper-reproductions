function result=check_samples(caseFolder,firstDir,secondDir)
% Verify both selected sets of all 1,000 samples using only the compact release.
% firstDir and optional secondDir contain files from shared_normals.py.
if nargin<3,secondDir=firstDir;end
reader=@(n)jsondecode(fileread(fullfile(caseFolder,n)));
f=reader('inputs.json');
states=struct('python',reader('python.json'),'matlab',reader('matlab.json'));
assert(f.U+6*(f.satellite_db/10)==states.python.same_case && states.matlab.same_case==states.python.same_case);
result=replay_grid_mc(f,states,firstDir,secondDir);
mx=0;
for lang={'python','matlab'}
    l=lang{1};
    source=reader([l,'-samples.json']);
    for name={'NoRIS','TwoStage','AO'}
        k=name{1};ref=source.(k);v=result.(l).(k);
        assert(ref.selected_id==v.selected_id && numel(ref.samples)==1000);
        assert(all(isfinite(ref.samples)) && all(isfinite(v.samples)));
        mx=max(mx,max(abs(ref.samples(:)-v.samples(:))));
        assert(mx<1e-9 && abs(v.rate-ref.rate)<1e-9 && abs(v.sample_mean-ref.sample_mean)<1e-9);
        assert(abs(v.se-ref.se)<1e-9 && abs(v.empirical_ratio-ref.empirical_ratio)<1e-9);
    end
end
result.checked=6000;result.max_abs=mx;
fprintf('Checked 6,000 sample rates. Maximum absolute difference %.6g\n',mx);
end
