function report=check_direct()
% Independent replay of every fixed direct-link terminal state.
base=fileparts(mfilename('fullpath'));
first=fullfile(base,'..','fixed');
powers=jsondecode(fileread(fullfile(first,'summary.json')));
weights=jsondecode(fileread(fullfile(base,'summary.json')));
grid=[(1:9)/10 1:9 10:10:90 100:100:1000];
assert(isequal(weights.weights(:)',grid) && numel(powers.settings)==20)
total=0;peak=0;th=0;full=zeros(2,2);allstop=zeros(2,2);missing=0;
entries={'python','matlab'};
for z=0:56
    offset=z-20;
    if offset==18,continue;end % Weight 10 belongs to the 30 dBm series.
    if z<20
        j=z;rho=10;
        pages=cell(10,1);
        for i=1:10
            pages{i}=fullfile(first,'endpoints',sprintf('values-%04d.json',j*100+(i-1)*10));
        end
        lane=1;points=pick(powers.settings,j+1);
    else
        j=7;rho=grid(offset+1);
        files=dir(fullfile(base,'states',sprintf('weight-%02d-*.json',offset)));
        pages=fullfile({files.folder},{files.name});
        lane=2;points=pick(weights.points,offset+1);
        assert(points.index==offset && points.weight==rho && ~points.reused)
    end
    config=pick(powers.settings,j+1);
    if j<10,b=0;else,b=j;end
    path=jsondecode(fileread(fullfile(base,'paths',sprintf('panel-%02d.json',b))));
    assert(path.index==b && path.users==config.users && isequal(path.shape,config.shape))
    [xy,S,t]=array_response(config);
    g=0;metrics=zeros(100,3,2);flags=false(100,2,2);
    for p=1:numel(pages)
        data=jsondecode(fileread(pages{p}));
        for i=1:numel(data)
            row=pick(data,i);geom=pick(path.cells,g+1);
            assert(row.index==100*j+g && geom.channel==g)
            H=direct_channel(xy,geom,config);
            g=g+1;
            for l=1:2
                v=row.(entries{l});
                X=complex(v.w(:,:,1),v.w(:,:,2));
                assert(isequal(size(X),[size(H,1),sum(size(H))]))
                assert(sum(abs(X).^2,'all')<=config.power+1e-7)
                Y=abs(H'*X).^2;
                k=size(H,2);desired=diag(Y);
                Y(1:k+1:k*k)=0;
                sinr=desired./(.001+sum(Y,2));
                rate=sum(log1p(sinr))/log(2);
                pattern=sum(abs(S'*X).^2,2);
                dot_target=t'*pattern;
                assert(dot_target>1e-14)
                a=(pattern'*pattern)/dot_target;
                nmse=norm(pattern/a-t)^2/2;
                utility=rate-rho*nmse;
                v1=[rate;nmse;utility;a;sinr];
                v2=[v.rate;v.nmse;v.utility;v.iota;v.sinr(:)];
                delta=max(abs(v1-v2)./max(1,abs(v1)));
                assert(isfinite(delta) && delta<1e-7)
                peak=max(peak,delta);
                metrics(g,:,l)=[rate nmse utility];
                [flags(g,l,1),flags(g,l,2),old]=check_blocks(v,config.power);
                missing=missing+old;
            end
        end
    end
    assert(g==100)
    total=total+g;
    th=max(th,compare_means(points,metrics,flags,entries));
    full(lane,:)=full(lane,:)+sum(flags(:,:,1),1);
    allstop(lane,:)=allstop(lane,:)+sum(flags(:,:,2),1);
    if j==7 && z<20
        w=pick(weights.points,19);
        assert(w.reused && w.weight==10)
        th=max(th,compare_means(w,metrics,flags,entries));
        full(2,:)=full(2,:)+sum(flags(:,:,1),1);
        allstop(2,:)=allstop(2,:)+sum(flags(:,:,2),1);
    end
end
assert(total==5600 && all(full(1,:)==1886))
report=struct('states_per_language',total,'max_scaled_error',peak,'max_mean_error',th,...
    'full',full,'outer',allstop,'without_block_details',missing);
end

function [xy,S,t]=array_response(c)
[r,l]=ndgrid(0:c.shape(1)-1,0:c.shape(2)-1);
xy=[r(:)-(c.shape(1)-1)/2,l(:)-(c.shape(2)-1)/2];
[e,a]=ndgrid(-45:18:45,-180:36:180);
e=e(:);a=a(:);
S=element(xy,[cosd(e).*cosd(a),cosd(e).*sind(a),sind(e)],c.b);
t=double((18<=a & a<=36 & 18<=e & e<=36)|(126<=a & a<=144 & 0<=e & e<=18));
assert(sum(t)==2 && numel(t)==66)
end

function w=element(xy,d,b)
assert(max(abs(sum(d.^2,2)-1))<1e-12)
mask=d(:,3)>0;
pattern=zeros(size(mask));
pattern(mask)=sqrt(2*(b+1))*d(mask,3).^(b/2);
w=exp(1i*pi*(xy*d(:,1:2)')).*pattern.';
end

function H=direct_channel(xy,v,c)
K=c.users;
H=zeros(size(xy,1),K);
g=complex(v.real,v.imag);
for k=1:K
    d=reshape(v.directions(k,:,:),2,3);
    H(:,k)=element(xy,d,c.b)*g(k,:).';
end
end

function s=pick(a,j)
if iscell(a),s=a{j};else,s=a(j);end
end

function [all_ok,outer,old]=check_blocks(v,power)
old=strcmp(v.source,'earlier');
if old
    assert(v.full && v.ao_stop && ~isfield(v,'history'))
    all_ok=v.full;outer=v.ao_stop;
    return
end
T=v.history;
if iscell(T)
    for k=1:numel(T)
        row=T{k};
        if iscell(row)
            for m=1:numel(row)
                if isempty(row{m}),row{m}=NaN;end
            end
            row=cell2mat(row);
        end
        T{k}=row(:).';
    end
    T=vertcat(T{:});
end
if isvector(T),T=T(:).';end
assert(size(T,2)==15 && size(T,1)==v.iterations && 1<=v.iterations && v.iterations<=500)
assert(all(isfinite(T(:,[1:11 15])),'all'))
assert(all(0<T(:,1)) && all(T(:,4)==floor(T(:,4))) && all(T(:,4)>=1 & T(:,4)<=10000))
assert(all(T(:,10)<=power+1e-7) && all(T(:,10)>0) && all(T(:,9)>=-1e-7))
assert(all(T(:,3)>=T(:,2)-1e-7) && all(T(:,15)>=T(:,3)-1e-7))
assert(all(T(2:end,2)==T(1:end-1,15)) && T(end,15)==v.utility)
code=double(T(:,6)<1e-6);
code(~code & T(:,7)<1e-6)=2;
assert(all(code==T(:,5)) && all(code~=0 | T(:,4)==10000))
relative=(T(:,15)-T(:,2))./max(realmin,abs(T(:,2)));
stop=relative<1e-5;
outer=stop(end);
all_ok=outer && all(code>0);
assert(~any(stop(1:end-1)) && (outer || v.iterations==500))
assert(outer==v.ao_stop && all_ok==v.full)
end

function peak=compare_means(point,metrics,flags,labels)
names={'rate','nmse','utility'};
peak=0;
for l=1:2
    s=point.(labels{l});
    assert(s.full==nnz(flags(:,l,1)) && s.outer_passes==nnz(flags(:,l,2)))
    for k=1:3
        a=metrics(:,k,l);v=s.(names{k});
        err=max(abs([mean(a)-v.mean,std(a)/10-v.se]));
        assert(err<1e-7)
        peak=max(peak,err);
    end
end
end
