function q=short_native()
%SHORT_NATIVE Self-contained independent physical checks on selected draws.
root=fullfile(fileparts(mfilename('fullpath')),'sample');
z.data=readmatrix(fullfile(root,'controls.csv'));
z.marks=readmatrix(fullfile(root,'marks.csv'));
angles=readmatrix(fullfile(root,'angles.csv'));
z.trial=zeros(4790,7);
z.trial(1+angles(:,1),:)=angles(:,2:end);
[q,scores,names]=coupled_values(z,[]);
data=readmatrix(fullfile(root,'checks.csv'));
assert(isequal(scores(:,1:4),data(:,1:4)))
[ok,col]=ismember({'rate','nmse','utility','ordinary','side','micro','tick'},names);
assert(all(ok))
diff=max(abs(scores(:,col)-data(:,5:end)),[],1);
q.keys=numel(unique(data(:,1)));
q.error=max(diff(1:3));
q.residual=max(diff(4:5));
q.probes=max(diff(6:7));
q.clear=nnz(scores(:,strcmp(names,'clear')));
assert(q.error<1e-7 && q.residual<1e-6 && q.probes<1e-7)
assert(q.clear==nnz(data(:,2)~=1) && all(scores(:,strcmp(names,'stable'))))
idx=data(:,2)>0;
assert(all(scores(idx,strcmp(names,'length'))<=1e-4+1e-12))
assert(all(scores(idx,strcmp(names,'margin'))>4.9e-13))
assert(all(scores(:,strcmp(names,'overlap'))>1e-14))
assert(all(scores(:,strcmp(names,'square'))>1e-20))
assert(all(scores(:,strcmp(names,'power_error'))<1e-9))
assert(all(scores(:,strcmp(names,'modulus'))<1e-9))
assert(all(scores(:,strcmp(names,'box'))<1e-12))
end
