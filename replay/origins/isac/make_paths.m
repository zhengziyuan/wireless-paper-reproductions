function sets=make_paths(id)
% Regenerate input streams for all 100-draw panels, MATLAB R2022b.
% The archived study offset the stream by forming orth(randn+i*randn)
% before drawing any direction. Keep that consumption order at each size.
if nargin<1, id=1:100; end
prior=rng();
cleanup=onCleanup(@() rng(prior)); %#ok<NASGU>
dims=[4,2; (4:8)',3*ones(5,1); 8,2; 8*ones(3,1),(4:6)'];
sets=cell(size(dims,1),1);
for d=1:size(dims,1)
    m=dims(d,1); k=dims(d,2);
    values=zeros(numel(id),1+2*m*k+16*k+12);
    for s=1:numel(id)
        rng(20251021+id(s),'twister');
        Y=randn(m,k)+1i*randn(m,k);
        S=orth(Y);
        row=[id(s),real(S(:))',imag(S(:))'];
        for j=1:2*k
            row=[row,rand(1,4),randn(1,2),randn(1,2)]; %#ok<AGROW>
        end
        values(s,:)=[row,rand(1,8),randn(1,2),randn(1,2)];
    end
    sets{d}=struct('m',m,'k',k,'samples',values);
end
end
