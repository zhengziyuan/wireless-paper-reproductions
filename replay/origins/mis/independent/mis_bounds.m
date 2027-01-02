function out=mis_bounds(file)
%MIS_BOUNDS Verify every stationary comparison in the original phase space.
if nargin==0
    file=fullfile(fileparts(mfilename('fullpath')),'fixed-bounds.json');
end
bank=struct2cell(jsondecode(fileread(file)));
assert(numel(bank)==127)
maxima=zeros(1,4);
codes=cell(size(bank));
for i=1:numel(bank)
    q=bank{i};
    codes{i}=q.code;
    g=mis_layout(q.code);
    assert(g.N==0)
    A=g.A(g.lift,:);
    w=q.user_weights(:);
    t=q.diagonal(:);
    assert(numel(w)==g.K && min(w)>=0 && abs(sum(w)-1)<1e-10)
    assert(numel(t)==g.M && min(t)>0 && abs(mean(t)-1)<1e-10)
    B=sqrt(w./t.').*A;
    val=.01*g.M*max(real(eig(B*B')));
    uniform=.01*g.M/g.K*max(real(eig(A*A')));
    slack=diag(t*(q.upper/(.01*g.M)))-A'*(w.*A);
    e=[abs(val-q.upper),abs(uniform-q.uniform),abs(min(real(eig(slack)))),...
        norm(slack-slack','fro')];
    assert(max(e)<1e-8 && val<=uniform+1e-8)
    maxima=max(maxima,e);
end
assert(numel(unique(codes))==numel(bank))
out=struct('controls',numel(bank),'max_errors',maxima);
end
