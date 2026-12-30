function out=finite_arrays(file,first,last,budget)
% Original finite channel ensemble. Permute sites independently of channel index.
% first and last have zero-based, half-open semantics.
if nargin<4,budget=inf;end
job=jsondecode(fileread(file));n=job.N;
assert(ismember(n,[4 6]) && job.M==n-1 && job.kappa==100 && job.power==1);
here=fileparts(mfilename('fullpath'));
if isfolder(fullfile(here,'..','models'))
    p=path;cleanup=onCleanup(@()path(p));addpath(fullfile(here,'..','models'),'-begin');
end
right=1.6;if n==6,right=2.4;end
[y,x]=ndgrid(linspace(-1.6,right,3),[-1.6 0 1.6]);grid=[x(:),y(:)];
assert(0<=first && last<=factorial(9)/factorial(9-n) && first<last);
left=factorial(9-(1:n))/factorial(9-n);
t=tic;rows=zeros(last-first,2);power=0;leak=0;
for i=first:last-1
    idx=i;pool=1:9;sites=zeros(1,n);
    for j=1:n
        pos=floor(idx/left(j))+1;
        sites(j)=pool(pos);pool(pos)=[];
        idx=rem(idx,left(j));
    end
    assert(idx==0);
    [u,p,~]=user_receiver(job,grid(sites,:),'MRT');
    [v,q,e]=user_receiver(job,grid(sites,:),'ZF');
    rows(i-first+1,:)=[mean(u) mean(v)];
    power=max([power p q]);leak=max(leak,e);
    if toc(t)>=budget,break;end
end
out=struct('N',n,'begin',first,'next',i+1,'means',rows(1:i-first+1,:),...
    'power',power,'leak',leak,'elapsed',toc(t));
end
