function d=mis_prefix(scores,movable)
%MIS_PREFIX Nested empirical budgets and a stratified bootstrap for maxima.
% Input is the best physical score reached from each screening start.
s=scores(:);
n=numel(s);
P=[200 300 768 2400 4800 6000];
P=unique([P(P<n),n]);
assert(n>=8 && mod(n,4)==0)
d=struct('prefix_counts',P);
peaks=cummax(s);
d.prefix_best=peaks(P).';
d.prefix_mean=arrayfun(@(k) mean(s(1:k)),P);
d.prefix_variance=arrayfun(@(k) var(s(1:k),0),P);
% The first vector is always the same matched ray. Resample the remaining
% starts within their own class. Evaluate the maximum CDF analytically.
group=3*ones(n,1);
group(1:4:end)=1;
if movable
    group(2:4:end)=2;
end
group(1)=0;
[x,order]=sort(s);
logcdf=zeros(n,numel(P));
for j=1:3
    idx=group==j;
    if ~any(idx),continue,end
    count=cumsum(idx);
    logcdf=logcdf+log(cumsum(idx(order))/sum(idx))*count(P).';
end
cdf=exp(logcdf);
cdf(x<s(1),:)=0;
% Equal scores occupy consecutive entries. For the fixed anchor itself,
% include any mass below its rank at that rank.
weights=diff([zeros(1,numel(P));cdf]);
assert(max(abs(sum(weights,1)-1))<1e-10 && min(weights(:))>=-1e-12)
d.peak_mean=x.'*weights;
d.peak_sd=sqrt(max(0,sum(weights.*(x-d.peak_mean).^2,1)));
end
