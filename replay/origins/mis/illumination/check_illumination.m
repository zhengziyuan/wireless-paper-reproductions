function report=check_illumination(root,include_ranges)
%CHECK_ILLUMINATION Physical target powers, field signs and alphabet bounds.
% Include distances/ by default. Use check_illumination([],false) for plane waves only.
if nargin<1 || isempty(root),root=fileparts(mfilename('fullpath'));end
if nargin<2,include_ranges=true;end
upstream=fileparts(fileparts(mfilename('fullpath')));
ref=[(.04*.0016)^2/.001,10^(-7.388)];
name={'archived','declared'};
label={'ris','pulse'};
words=cell(540,1);
last=jsondecode(fileread(fullfile(root,'last.json')));
applied=false(1,numel(last));
sphereLast=[];
if include_ranges
    sphereLast=jsondecode(fileread(fullfile(root,'sphere-last.json')));
end
extraChecks=0;
for j=0:30:510
    pack=jsondecode(fileread(fullfile(root,'search',sprintf('part-%03d.json',j))));
    assert(numel(pack)==30)
    for l=1:30,words{j+l}=record(pack,l);end
end
% Python indexes cells row first. Columns vary fastest in stored words.
[col,row]=ndgrid(0:9,0:9);
row=row(:);col=col(:);
ramp=2*pi/3*row;
A0=exp(1i*ramp/2).';
B0=zeros(3,100);
for i=1:3
    B0(i,:)=A0.*exp((i-2)*1i*ramp.');
end
signedPeaks=[beam(B0(1,:),1),beam(B0(3,:),1)];
assert(max(abs(signedPeaks-[70,100]))<1e-9)
tested=0;upperChecks=0;idx=0;peak=zeros(1,6);
S=zeros(12,2,3,3);
held=cell(2,12,6,3);
for g=1:2
    for sign=-1:1
        if sign>=0
            if sign==0,suffix='normal';else,suffix='records';end
            data=jsondecode(fileread(fullfile(upstream,[label{g} '-' suffix '.json'])));
            assert(numel(data)==12)
        end
        for k=1:12
            if sign==-1
                t=jsondecode(fileread(fullfile(root,'stops',sprintf('%s-%02d.json',name{g},k-1))));
            else
                t=record(data,k);
            end
            j=mod(k-1,6);
            f=15+(k>6);
            assert(t.figure==f && t.point==j && t.incidence==sign)
            [a,b,p]=angles(f,j,ref(g));
            A=exp(1i*((a+sign)*ramp.'+(2*pi/3)*b*col.'));
            K=numel(a);
            v=nan(K,3);
            assert(numel(t.values)==3*K)
            for r=1:3*K
                q=record(t.values,r);
                i=q.target+1;
                bits=q.bits;
                assert(i>=1 && i<=K && any(bits==[0 1 2]) && isnan(v(i,bits+1)))
                C=A([i,setdiff(1:K,i)],:);
                z=components(q.phase);w=components(q.weights);
                assert(numel(z)==100 && numel(w)==K-1)
                peak(1)=max(peak(1),max(abs(abs(z)-1)));
                level=power_ratio(C,z,p);
                residual=C(1,:)-w.'*C(2:end,:);
                bound=p*norm([beam(residual,bits)+1e-8;abs(w)/p^.25],4/3)^4;
                peak(2)=max(peak(2),abs(level-q.sinr)/(1+q.sinr));
                peak(3)=max(peak(3),abs(bound-q.upper)/(1+q.upper));
                assert(level<=bound+1e-7)
                if bits
                    assert(max(abs(z.^(2^bits)-1))<1e-9)
                    idx=idx+1;
                    item=words{idx};
                    keys=item.key;
                    assert(strcmp(keys{1},name{g}) && isequal(reshape(cell2mat(keys(2:end)),1,[]),[sign f j i-1 bits]))
                    digits=item.word(:);
                    assert(numel(digits)==100 && all(digits==fix(digits) & digits>=0 & digits<2^bits))
                    phase=exp((2i*pi/2^bits)*digits);
                    candidate=power_ratio(C,phase,p);
                    peak(4)=max(peak(4),abs(item.sinr-candidate)/(1+candidate));
                    assert(level<=candidate+1e-8 && candidate<=bound+1e-7 && candidate<=item.upper+1e-7)
                    level=candidate;z=phase;
                    upperChecks=upperChecks+101;
                    for u=1:numel(last)
                        item2=record(last,u);
                        if ~isequal(item2.key,keys),continue,end
                        assert(~applied(u))
                        digits=item2.word(:);
                        assert(numel(digits)==100 && all(digits==fix(digits) & digits>=0 & digits<2^bits))
                        z=exp((2i*pi/2^bits)*digits);
                        actual=power_ratio(C,z,p);
                        assert(abs(level-item2.before)<1e-7 && abs(actual-item2.sinr)<1e-7)
                        assert(actual>=level-1e-8 && actual<=item.upper+1e-7)
                        applied(u)=true;level=actual;
                    end
                end
                if sign==-1,held{g,k,i,bits+1}=z;end
                v(i,bits+1)=level;
                tested=tested+1;
            end
            assert(all(isfinite(v(:))) && all(v(:)>0))
            S(k,g,sign+2,:)=reshape(10*log10(min(v,[],1)),1,1,1,3);
        end
    end
end
assert(tested==810 && idx==540 && max(peak)<1e-8 && all(applied))
D=max(abs(S(:,:,1,:)-S(:,:,3,:)),[],1);
assert(max(D(:,:,:,1),[],'all')<1e-7)
controlCount=0;fixed=0;rangeChecks=0;rangePeak=zeros(1,4);rangePhases=0;
for group=0:6
    data=jsondecode(fileread(fullfile(root,'polish',sprintf('group-%d.json',group))));
    assert(data.group==group && numel(data.results)==2+10*(group==0))
    for j=1:numel(data.results)
        item=record(data.results,j);
        g=mod(j-1,2)+1;
        if group==0,f=15;k=floor((j-1)/2);else,f=16;k=group-1;end
        assert(item.point==k && strcmp(item.name,name{g}))
        [a,b,p]=angles(f,k,ref(g));
        assert(abs(p-item.level)<1e-15)
        for which={'first','chosen'}
            q=item.(which{1});
            err=verify_pair(q,a,b,p,row,col);
            peak(5:6)=max(peak(5:6),err);
            fixed=fixed+q.price.passed;
            controlCount=controlCount+1;
        end
        if include_ranges
            pos=k+6*(f-15);
            for h=1:2
                field=pos+12*(g-1)+24*(h-1);
                rec=jsondecode(fileread(fullfile(root,'distances',sprintf('field-%02d.json',field))));
                assert(rec.id==field && rec.figure==f && rec.point==k && strcmp(rec.scale,name{g}))
                A=two_paths(a,b,row,col,h,rec);
                chk=verify_pair(rec.mobile,a,b,p,row,col,A);
                old=held_mobile(item.chosen.x,A,p,row,col);
                chk(1)=max(chk(1),abs(old-rec.mobile.old));
                assert(rec.mobile.old<=rec.mobile.metrics.worst+1e-7)
                [err,extra]=sphere_beams(rec.electronic,A,p,held(g,pos+1,:,:),field,sphereLast);
                extraChecks=extraChecks+extra;
                rangePeak=max(rangePeak,[chk,err]);
                rangePhases=rangePhases+1;
                rangeChecks=rangeChecks+numel(rec.electronic);
            end
        end
    end
end
assert(controlCount==48 && max(peak)<1e-7)
if include_ranges
    assert(extraChecks==numel(sphereLast))
    assert(rangeChecks==540 && rangePhases==48 && max(rangePeak)<1e-7)
end
report=struct('electronic',tested,'extended',nnz(applied),'discrete',idx,'support_sums',upperChecks,...
    'sign_change_dB',reshape(D,2,3),'binary_single_target',signedPeaks,...
    'movable',controlCount,'branch_checks',fixed,'errors',peak,...
    'extra_checks',extraChecks,'spherical_ris',rangeChecks,'spherical_mis',rangePhases,'distance_errors',rangePeak);
end

function x=record(z,k)
if iscell(z),x=z{k};else,x=z(k);end
end

function z=components(a)
a=reshape(a,[],2);
z=complex(a(:,1),a(:,2));
end

function [a,b,p]=angles(f,j,reference)
if f==15
    az=[0;90;0;90];pol=[30;30;70;70];dbm=15+3*j;
else
    az=linspace(0,90,j+1)';if j==0,az=45;end
    pol=50;dbm=30;
end
a=sind(pol).*cosd(az);
b=sind(pol).*sind(az);
p=reference*10^((dbm-30)/10);
end

function value=power_ratio(C,v,p)
energy=p*abs(C*v).^4;
value=energy(1)/(1+sum(energy(2:end)));
end

function v=beam(c,bits)
if bits==0,v=norm(c,1);return,end
step=2*pi/2^bits;
x=c.*exp(-1i*step*floor(angle(c)/step+.5));
[~,order]=sort(angle(x));
v=max(abs(sum(x)+[0,cumsum((exp(1i*step)-1)*x(order))]));
end

function err=verify_pair(q,a,b,p,row,col,distances)
K=numel(a);x=q.x(:);assert(numel(x)==164)
order=q.price.schedule(:)+1;
assert(numel(unique(order))==K && all(order>=1 & order<=9 & order==fix(order)))
assert(isequal(order,q.metrics.schedule(:)+1))
X=exp(1i*x(1:100));T=exp(1i*x(101:end));
physical=exp((2i*pi/3)*((a-1)*row.'+b*col.'));
plate=X.*exp((2i*pi/3)*row);
plain=exp((2i*pi/3)*(a*row.'+b*col.'));
if nargin==7,physical=distances;plate=X;plain=distances;end
rates=zeros(K,9);slope=zeros(K,164);
for s=1:9
    i=floor((s-1)/3);j=mod(s-1,3);
    id=find(row>=i & row<=i+7 & col>=j & col<=j+7);
    z=plate;z(id)=z(id).*T;
    m=X;m(id)=m(id).*T;
    components=physical.*z.';
    field=sum(components,2);
    assert(max(abs(field-plain*m))<1e-9)
    gain=p*abs(field).^4;
    d=-4*p*abs(field).^2.*imag(conj(field).*components);
    for k=1:K
        others=setdiff(1:K,k);
        den=1+sum(gain(others));
        rates(k,s)=gain(k)/den;
        if order(k)==s
            coeff=d(k,:)/gain(k)-sum(d(others,:),1)/den;
            slope(k,:)=[coeff,coeff(id)];
        end
    end
end
actual=10*log10(max(rates,[],2));
value=log(rates(sub2ind(size(rates),(1:K)',order)));
assert(max(abs(actual-(10/log(10))*value))<1e-7)
weights=q.price.multipliers(:);
assert(numel(weights)==K && all(weights>=0) && abs(sum(weights)-1)<1e-9)
g=norm(slope'*weights);
gap=weights'*(value-min(value));
err=[max(abs([min(actual)-q.metrics.worst;actual-q.metrics.per_target(:)])),...
    max(abs([g-q.price.gradient,gap-q.price.slack]))];
assert(q.price.passed==(g<=1e-5 && gap<=1e-6))
end

function A=two_paths(a,b,row,col,h,rec)
labels={'phase','spread'};
assert(strcmp(rec.mode,labels{h}) && rec.wavelength==0.025 && rec.radius==10)
x=(row.'-4.5)/120;
y=(col.'-4.5)/120;
d=hypot(x+10,y);
z=10*sqrt(1-a.^2-b.^2);
e=sqrt((10*a-x).^2+(10*b-y).^2+z.^2);
A=exp((-2i*pi/.025)*((d-10)+(e-10)));
if h==2,A=A.*(100./(d.*e));end
end

function minimum=held_mobile(x,A,p,row,col)
x=x(:);X=exp(1i*(x(1:100)+(2*pi/3)*row));T=exp(1i*x(101:end));
best=zeros(size(A,1),1);
for i=0:2
    for j=0:2
        id=find(row>=i & row<=i+7 & col>=j & col<=j+7);
        z=X;z(id)=z(id).*T;
        energy=p*abs(A*z).^4;
        for k=1:length(energy)
            others=energy;others(k)=0;
            best(k)=max(best(k),energy(k)/(1+sum(others)));
        end
    end
end
minimum=10*log10(min(best));
end

function [err,extra]=sphere_beams(values,A,p,held,scenario,final)
extra=0;
K=size(A,1);assert(numel(values)==K*3)
used=false(K,3);
err=zeros(1,2);
for j=1:numel(values)
    q=record(values,j);
    i=q.target+1;b=q.bits;
    assert(~used(i,b+1) && q.initial.target==i-1 && q.initial.bits==b)
    used(i,b+1)=true;
    C=A([i,setdiff(1:K,i)],:);
    before=power_ratio(C,held{1,1,i,b+1},p);
    fresh=components(q.initial.phase);
    w=components(q.initial.weights);
    assert(numel(w)==K-1 && numel(fresh)==100 && max(abs(abs(fresh)-1))<1e-10)
    trial=power_ratio(C,fresh,p);
    r=C(1,:)-w.'*C(2:end,:);
    high=p*norm([beam(r,b)+1e-8;abs(w)/p^.25],4/3)^4;
    if b
        assert(max(abs(fresh.^(2^b)-1))<1e-9)
        digits=q.improved.word(:);
        assert(numel(digits)==100 && all(digits==fix(digits) & digits>=0 & digits<2^b))
        fresh=exp((2i*pi/2^b)*digits);
    end
    score=power_ratio(C,fresh,p);
    selected=max(score,before);
    assert(score+1e-7>=trial && selected<=q.upper+1e-7 && q.upper<=high+1e-7)
    delta=[before-q.held,trial-q.initial.sinr,score-q.fresh,selected-q.sinr];
    err(1)=max(err(1),max(abs(delta)));
    err(2)=max(err(2),abs(high-q.initial.upper));
    for r=1:numel(final)
        v=record(final,r);
        if ~isequal(v.key(:),[scenario;i-1;b]),continue,end
        digits=v.word(:);
        assert(b>0 && numel(digits)==100 && all(digits==fix(digits) & digits>=0 & digits<2^b))
        exact=power_ratio(C,exp((2i*pi/2^b)*digits),p);
        assert(abs(exact-v.sinr)<1e-7 && abs(score-v.before)<1e-7)
        assert(exact>=selected-1e-7 && exact<=q.upper+1e-7)
        extra=extra+1;
    end
end
assert(all(used,'all'))
end
