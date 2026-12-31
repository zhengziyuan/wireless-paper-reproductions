function report=grid_checks(root)
% Rebuild means, nesting tests and paired winner classes from saved rows.
% No regenerated phases, C library or original PDF is needed.
if nargin==0,root=fileparts(mfilename('fullpath'));end
ref=jsondecode(fileread(fullfile(root,'symmetries.json')));
names={'python','matlab'};methods={'MRT','ZF'};
counts=zeros(2,2,3);gaps=zeros(2,2,2);
drops=zeros(2,2,2);sets=zeros(2,1);
num=0;
for h=1:2
    n=2+2*h;
    if n==4
        base=fullfile(root,'..','lattice');pattern='points-%03d.json';
        step=20;first=208;last=18;
    else
        base=fullfile(root,'..','six-antenna');pattern='scores-%04d.json';
        step=40;first=200;last=12;
    end
    panel=fullfile(root,sprintf('fig%d',17+n/2));
    s=jsondecode(fileread(fullfile(panel,'summary.json')));
    assert(s.N==n && isequal(s.axes(:),(3:last)') && s.geometries==100*(last-2))
    q=zeros(100,last-2,2,2,3);
    total=0;start=0;
    while start<s.geometries
        early=start<first;
        if early
            file=fullfile(base,sprintf(pattern,start));
            take=min(step,first-start);
        else
            file=fullfile(panel,sprintf('cases-%04d.json',start));
            take=min(20/h,s.geometries-start);
        end
        page=jsondecode(fileread(file));
        assert(numel(page)>=take && (early || numel(page)==take))
        for i=1:take
            if iscell(page),r=page{i};else,r=page(i);end
            j=start+i-1;d=3+floor(j/100);g=mod(j,100);
            if early && n==4
                assert(r.ordinal==j)
            elseif early
                assert(r.D==d && r.index==g)
            else
                assert(r.N==n && r.D==d && r.g==g)
            end
            z=s.feasible(d-2);
            assert(z>=1 && z<=nchoosek(d*d,n))
            total=total+z;
            for u=1:2
                id=zeros(n,2);
                for l=1:2
                    v=r.(names{l}).(methods{u});
                    if early && n==4
                        idx=v.winner(:);b=v.statistical;count=v.feasible;a=v.mean;
                    else
                        idx=v.indices(:);b=v.score;count=v.total;
                        if early
                            if isfield(v,'native_mean'),a=v.native_mean;else,a=v.mean;end
                        else
                            a=v.implementation_mean;
                        end
                    end
                    assert(numel(idx)==n && min(idx)>=0 && max(idx)<d*d && ...
                        all(diff(idx)>0) && all(fix(idx)==idx))
                    assert(count==z && v.ties>=1 && v.ties<=z && abs(a-v.mean)<1e-8)
                    assert(v.power_error>=0 && v.power_error<1e-8 && v.leak>=0 && v.leak<1e-9)
                    assert(a>0 && a<100 && b>0 && b<100)
                    id(:,l)=idx;
                    q(g+1,d-2,u,l,:)=reshape([a b double(v.ties>1)],1,1,1,1,3);
                end
                cls=equivalence(id,d);
                counts(h,u,cls)=counts(h,u,cls)+1;
                num=num+1;
            end
        end
        start=start+take;
    end
    assert(s.covered_per_mode==total)
    sets(h)=total;
    for u=1:2
        c=ref.(sprintf('x%d',n)).(methods{u}).counts;
        assert(isequal(squeeze(counts(h,u,:)),[c.same;c.translation;c.inversion]))
        for l=1:2
            row=s.(names{l}).(methods{u});
            values=q(:,:,u,l,1);scores=q(:,:,u,l,2);
            assert(numel(row.points)==last-2 && all(isfinite(q),'all'))
            peak=0;seen=0;
            for j=1:last-2
                a=values(:,j);v=row.points(j);
                delta=[mean(a)-v.mean,std(a)/10-v.se,mean(scores(:,j))-v.theoretical, ...
                    mean(a)-v.reference-v.signed];
                assert(max(abs(delta))<1e-10 && v.multiple==sum(q(:,j,u,l,3)))
                peak=max(peak,abs(mean(a)-v.reference));
                for k=j+1:last-2
                    if mod(k+1,j+1)~=0,continue;end
                    seen=seen+1;r=row.nested(seen);
                    assert(r.smaller==j+2 && r.larger==k+2 && max(scores(:,j)-scores(:,k))<1e-8)
                    lost=a-values(:,k);
                    count=sum(lost>1e-8);
                    assert(count==r.draw_average_decreases && abs(max(0,max(lost))-r.largest)<1e-10)
                    drops(h,u,l)=drops(h,u,l)+count;
                end
            end
            assert(seen==numel(row.nested) && abs(peak-row.maximum_plot_gap)<1e-10)
            gaps(h,u,l)=peak;
        end
    end
end
totals=squeeze(sum(sum(counts,1),2));
assert(num==5200 && sum(totals)==num)
report=struct('winner_pairs',num,'same',totals(1),'translations',totals(2),'inversions',totals(3), ...
    'sets_per_method',sets,'largest_reference_difference',max(gaps,[],'all'), ...
    'lower_sample_means',sum(drops,'all'));
end

function c=equivalence(ids,d)
if isequal(ids(:,1),ids(:,2)),c=1;return;end
x=floor(ids/d);y=mod(ids,d);
a=[x(:,1),y(:,1)];b=[x(:,2),y(:,2)];
if isequal(a-min(a),b-min(b)),c=2;return;end
% Both input lists use the same index order. Inversion reverses it.
v=-flipud(b);
assert(isequal(a-min(a),v-min(v)),'Grid winners have different shapes.')
c=3;
end
