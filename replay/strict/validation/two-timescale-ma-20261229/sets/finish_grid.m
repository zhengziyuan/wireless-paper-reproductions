function record=finish_grid(job,short)
% Reconstruct MATLAB primitives, rank all placements in each candidate
% orbit exactly, then evaluate one complete draw ensemble in index order.
[P,wire]=grid_model(job);
n=job.N; m=n-1;
record=struct('g',job.realization);
d=java.security.MessageDigest.getInstance('SHA-256');
bytes=uint8(hex2dec(reshape(wire,2,[])'));
d.update(bytes);
record.digest=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
sc=permute(complex(job.nlos_re,job.nlos_im),[2,3,1]);
assert(isequal(size(sc),[n,m,1000]));
for mode={'MRT','ZF'}
    key=mode{1};
    sets=short.(key).sets+1;
    if numel(sets)==n,sets=reshape(sets,1,[]);end
    assert(isequal(size(sets),[short.(key).finalists,n]));
    assert(min(sets(:))>=1 && max(sets(:))<=size(P.grid,1));
    for i=1:n-1
        for j=i+1:n
            z=P.grid(sets(:,i),:)-P.grid(sets(:,j),:);
            assert(min(sum(z.^2,2))>=.25-1e-14);
        end
    end
    [win,ties,decimal]=exact_grid(P,sets,key);
    H=(10*P.waves(win,:)+sc).*sqrt(P.beta/(1e-11*101));
    if strcmp(key,'MRT')
        W=H./sqrt(sum(abs(H).^2,[1,2]));
    else
        W=zeros(size(H));
        for j=1:size(H,3)
            h=H(:,:,j);
            w=h/(h'*h);
            W(:,:,j)=w./sqrt(m*sum(abs(w).^2,1));
        end
    end
    power=max(abs(sum(abs(W).^2,[1,2])-1),[],'all');
    Z=abs(pagemtimes(H,'ctranspose',W,'none')).^2;
    D=reshape(Z,m*m,[]);sig=D(1:m+1:end,:);D(1:m+1:end,:)=0;
    rate=sum(log2(1+sig./(1+reshape(sum(reshape(D,m,m,[]),2),m,[]))),1);
    leak=0;
    if strcmp(key,'ZF'),leak=sqrt(max(D,[],'all')*1.e-11);end
    assert(all(isfinite(rate)) && min(rate)>0 && power<1e-8 && leak<1e-9);
    out=struct('indices',win-1,'ties',ties,'power_error',power,'leak',leak,'mean',mean(rate));
    out.product=decimal;
    out.rates=reshape(num2hex(rate(:)).',1,[]);
    record.(key)=out;
end
end
