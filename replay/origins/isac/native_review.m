function result=native_review()
% Verify seed 1 of every released setting without optimization or toolboxes.
% Full replay of every terminal state uses verify_states(files).
home=fileparts(mfilename('fullpath'));
metadata=jsondecode(fileread(fullfile(home,'run.json')));
kinds=metadata.columns;
list=dir(fullfile(home,'samples','cases-*.json'));
assert(~isempty(list));
pack.keys=kinds;
pack.jobs={};
for j=1:numel(list)
    rows=jsondecode(fileread(fullfile(list(j).folder,list(j).name)));
    for i=1:numel(rows)
        q=rows(i);
        s.config=q.config(:)';
        s.id=q.id;
        m=q.config(1)*q.config(2);
        k=q.config(3);
        w=reshape(q.beam(1,:)+1i*q.beam(2,:),m+k,m).';
        s.w=reshape(w,1,m,m+k);
        s.phase=q.phase(1,:)+1i*q.phase(2,:);
        s.angle=q.angle(:)';
        s.records=q.record(:)';
        assert(s.records(1)==1);
        pack.jobs{end+1}=s;
    end
end
assert(isequal(sort(cellfun(@(s)s.id,pack.jobs)),0:449));
result=verify_states({pack});
assert(result.count==450);
% A current MATLAB build can return different orthonormal column phases.
% Path variates and the communication subspace projector are invariant.
streams=make_paths();
stream_count=0;
delta=0;
for d=1:numel(streams)
    g=streams{d};
    z=readmatrix(fullfile(home,'draws',sprintf('m%dk%d.csv',g.m,g.k)),...
                 'FileType','text','Delimiter',',');
    a=g.m*g.k;
    basis=@(r)reshape(r(2:1+a)+1i*r(2+a:1+2*a),g.m,g.k);
    assert(isequal(size(z),size(g.samples))&&isequal(z(:,1),(1:100)'));
    for j=1:100
        O=basis(g.samples(j,:)); V=basis(z(j,:));
        delta=max(delta,norm(O*O'-V*V','fro'));
        delta=max(delta,max(abs(g.samples(j,2+2*a:end)-z(j,2+2*a:end))));
        stream_count=stream_count+1;
    end
end
assert(delta<1e-10&&stream_count==1000);
result.input_rows=stream_count;
result.seed_error=delta;
fprintf('ISAC    %d samples checked. Largest scaled residual difference %.3g.\n',...
        result.count,max(result.peak));
end
