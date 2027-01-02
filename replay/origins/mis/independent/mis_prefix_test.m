function err=mis_prefix_test()
%MIS_PREFIX_TEST Exhaustive eight-start check of the stratified resampling law.
s=[.4 .6 .2 .3 .3 .9 .7 .8];
err=zeros(1,2);
for mobile=[false true]
    d=mis_prefix(s,mobile);
    if mobile
        targeted=[2 6];
        uniform=[3 4 7 8];
    else
        targeted=[2 3 4 6 7 8];
        uniform=targeted;
    end
    v=cell(1,6);
    [v{1:6}]=ndgrid(targeted,targeted,uniform,uniform,uniform,uniform);
    peaks=max(s([1 5]))*ones(size(v{1}));
    for j=1:6
        peaks=max(peaks,s(v{j}));
    end
    err(1+double(mobile))=max(abs([mean(peaks(:))-d.peak_mean,...
        std(peaks(:),1)-d.peak_sd,max(s)-d.prefix_best]));
end
assert(max(err)<1e-10)
end
