function record=preprint_bounds(file,summary)
% Independently check normalized gain limits, curve ceilings and repeat controls.
if nargin<1
    root=fileparts(mfilename('fullpath'));
    file=fullfile(root,'v1.json');
    summary=fullfile(root,'check.json');
end
z=jsondecode(fileread(file));
q=jsondecode(fileread(summary));
peak=0;excess=0;above=0;shared=[];
for fig=2:3
    key=sprintf('x%d',fig);
    beam=z.annotations.(key);
    proof=q.beams.intervals.(key);
    A=10.^((beam.gain-0.005)/10);
    B=min(1,10.^((diag(beam.gain)+0.005)/10));
    A(1:10:81)=0;
    gain=10^(-73.88/10);
    t=400^4*gain;
    snr=t*B.^2./(1+t*sum(A.^2,2));
    ub=10*log10(snr);
    peak=max(peak,max(abs(ub-[proof.coherent].')));
    excess=excess+nnz(beam.sinr(:)-0.005>ub);
end
for j=1:numel(q.rows)
    if iscell(q.rows),v=q.rows{j};else,v=q.rows(j);end
    p=q.settings(v.key+1);
    M=prod(p.ms1);P=10^((p.power_dbm-30)/10);
    r=ceil(p.Kphi*p.Ktheta/prod(p.ms1-p.ms2+1));
    tau=gain*M^4*P;
    ub=10*log10(tau/(1+tau*(r-1)));
    peak=max(peak,abs(ub-v.bound.combined_db));
    assert((ub<v.reading-.001)==v.above);
    above=above+v.above;
    if r>1,shared(end+1)=v.reading-10*log10(1/(r-1));end %#ok<AGROW>
end
assert(numel(q.rows)==212 && excess==18 && above==140 && numel(shared)==2 && min(shared)>3);
for k=[5,7,11]
    pair=z.figures.(sprintf('x%d',k)).series;
    source=z.figures.(sprintf('x%d',k-1)).series;
    y=min([source.y],[],2);
    assert(max(abs(pair(end).y(:)-y))<.001);
end
assert(peak<1e-9);
record=struct('labels',excess,'count',numel(q.rows),'excess',above,'max_error',peak,'interference_margins',shared);
end
