function report=check_visits(folder,proofFile)
%CHECK_VISITS Rebuild fields, derivatives and the travel test from angles.
% Rows and columns are explicitly transposed between storage conventions.
% Pass [] and 'expanded.json' in this directory to include all updates.
if nargin<1 || isempty(folder)
    folder=fullfile(fileparts(mfilename('fullpath')),'states');
end
files=dir(fullfile(folder,'*.json'));
assert(numel(files)==47,'Need all 47 parts of the 705-configuration study')
tags={};
patches=[];
if nargin==2
    patches=jsondecode(fileread(proofFile));
    assert(numel(patches)==15)
end
used=false(numel(patches),1);
count=zeros(1,4);
peak=0; updated=0;
errors=zeros(1,5);
entries=0;
passed=zeros(1,3);
for p=1:numel(files)
    batch=jsondecode(fileread(fullfile(folder,files(p).name)));
    assert(numel(batch)==15 && strcmp(files(p).name,sprintf('block-%03d.json',15*(p-1))))
    for j=1:numel(batch)
        z=get_record(batch,j);
        dims=sscanf(z.code,'%dx%d-%dx%d-%d');
        assert(numel(dims)==5 && ~ismember(z.code,tags))
        tags{end+1}=z.code; %#ok<AGROW>
        a=dims(1); b=dims(2); c=dims(3); e=dims(4); K=dims(5);
        M=a*b; N=c*e;
        h=a-c+1; w=b-e+1;
        assert(all(dims>0) && h>=1 && w>=1 && h*w>1)
        loc=(0:h*w-1)';
        rr=floor(loc/w); cc=mod(loc,w);
        D=abs(rr-rr')+abs(cc-cc');
        az=linspace(-60,60,K)';
        [i0,j0]=ndgrid(0:a-1,0:b-1);
        response=exp(1i*pi*sind(45)*(sind(az)*i0(:)'+cosd(az)*j0(:)'));
        first=reshape(1:M,b,a).';
        mask=zeros(N,h*w);
        for u=1:h*w
            sub=first(rr(u)+(1:c),cc(u)+(1:e)).';
            mask(:,u)=sub(:);
        end
        scale=K/M^2;
        assert(numel(z.levels)==3 && z.trip==2*(h+w-2) && abs(z.scale-.01/scale)<1e-10)
        last=0;
        for k=1:3
            row=get_record(z.levels,k);
            screen=row.screen;
            if ~isempty(patches) && ~strcmp(row.status,'verified')
                found=false;
                for id=1:numel(patches)
                    item=get_record(patches,id);
                    if strcmp(z.code,item.code) && item.times==row.times
                        assert(~used(id) && abs(item.previous-row.value)<1e-9)
                        assert(item.value+1e-9>=row.value)
                        updated=updated+(item.value>row.value+1e-8);
                        used(id)=true;
                        row=item;
                        found=true;
                        break
                    end
                end
                assert(found)
            end
            branch=row.branch;
            budget=z.trip*2^(k-1);
            assert(row.budget==budget && row.times==2^(k-1))
            x=row.x(:);
            assert(numel(x)==M+N && all(isfinite(x)))
            site=branch.schedule(:)+1;
            assert(numel(site)==K && all(site==floor(site) & site>=1 & site<=h*w))
            closed=[1;site;1];
            moves=sum(D(sub2ind(size(D),closed(1:end-1),closed(2:end))));
            assert(moves==row.moves && moves<=budget)
            volts=exp(1i*x);
            top=reshape(volts(M+1:end),e,c).';
            A=zeros(M,h*w);
            for u=1:h*w
                cell1=reshape(volts(1:M),b,a).';
                rowset=rr(u)+(1:c); colset=cc(u)+(1:e);
                cell1(rowset,colset)=cell1(rowset,colset).*top;
                A(:,u)=cell1(:);
            end
            assert(max(abs(abs(A(:))-1))<1e-12)
            field=response*A;
            power=scale*abs(field).^2;
            q=power(sub2ind(size(power),(1:K)',site));
            low=min(q);
            errors(1)=max(errors(1),abs(low-row.value));
            assert(low+1e-8>=last && low+1e-8>=screen)
            last=low;
            % The stored optimum for fixed phases must be attainable,
            % and every improved threshold cut must disconnect the graph.
            ok=reach(power>=row.exact-1e-9,D);
            no=reach(power>row.exact+1e-9,D);
            assert(min(ok(end,:)+D(1,:))<=budget && min(no(end,:)+D(1,:))>budget)
            J=zeros(K,M+N);
            for u=1:K
                ph=field(u,site(u));
                g=-2*scale*imag(conj(ph)*response(u,:).*A(:,site(u)).');
                J(u,first(:))=g;
                J(u,M+(1:N))=J(u,mask(:,site(u)));
            end
            lambda=branch.multipliers(:);
            assert(numel(lambda)==K && min(lambda)>=0 && abs(sum(lambda)-1)<1e-9)
            residual=norm(J'*lambda);
            slack=lambda'*(q-low);
            errors(2)=max(errors(2),abs(residual-branch.gradient));
            errors(3)=max(errors(3),abs(slack-branch.slack));
            fixed=(residual<=1e-5 && slack<=1e-6);
            assert(fixed==branch.passed)
            cert=row.local;
            R=cert.radius;
            assert(R==1e-4)
            gap=2*scale*M*R^2;
            ceiling=power+2*R*scale*sqrt(M+N)*abs(field)+gap;
            possible=ceiling+2e-10>=low;
            allow=(reach(possible,D)+flipud(reach(flipud(possible),D)))<=budget;
            unique_site=(sum(allow,2)==1);
            assert(all(allow(sub2ind(size(allow),(1:K)',site))))
            assert(sum(allow(:))==cert.viable && sum(unique_site)==cert.forced)
            v=cert.weights(:);
            ceiling(~allow)=-inf;
            upper=min(max(ceiling,[],2))-low+2e-10;
            assert(numel(v)==K && all(v>=0) && all(v(~unique_site)==0))
            if sum(v)>0
                assert(abs(sum(v)-1)<1e-9)
                upper=min(upper,v'*(q-low)+R*norm(J'*v)+gap+2e-10);
            end
            errors(4)=max(errors(4),abs(upper-cert.upper));
            errors(5)=max(errors(5),abs(low*row_factor(M,K)-row.value*z.scale));
            local=(upper<=1e-6);
            done=fixed && local && row.exact-row.value<=1e-8;
            assert(local==cert.passed && done==strcmp(row.status,'verified'))
            if isfield(row,'proof')
                sub=row.proof;
                if strcmp(sub.proof,'separate')
                    [ceilingNow,total]=projected_prices(sub,field,power,response,A,mask,first,D,...
                                                        scale,low,budget,R,gap);
                    count(1)=count(1)+1;
                    count(4)=count(4)+total;
                elseif strcmp(sub.proof,'amplitude')
                    ceilingNow=K-low+2e-10;
                    count(2)=count(2)+1;
                else
                    assert(strcmp(sub.proof,'common'))
                    ceilingNow=upper;
                    count(3)=count(3)+1;
                end
                assert(abs(ceilingNow-sub.upper)<1e-9)
                peak=max(peak,abs(ceilingNow-sub.upper));
                local=ceilingNow<=1e-6;
                done=fixed && local && row.exact-row.value<=1e-8;
                assert(done==row.passed)
            end
            passed=passed+[fixed local done];
            entries=entries+1;
        end
    end
end
assert(all(errors<1e-8) && numel(tags)==705 && entries==2115)
report=struct('cases',numel(tags),'controls',entries,'fixed',passed(1),'local',passed(2),...
              'accepted',passed(3),'errors',errors);
assert(all(used))
if ~isempty(used)
    report.groups=count;
    report.projection_error=peak;
    report.improved=updated;
end
end

function x=get_record(s,i)
if iscell(s)
    x=s{i};
else
    x=s(i);
end
end

function results=reach(ok,D)
results=inf(size(ok));
results(1,:)=D(1,:);
results(1,~ok(1,:))=inf;
for i=2:size(ok,1)
    step=min(results(i-1,:)'+D,[],1);
    step(~ok(i,:))=inf;
    results(i,:)=step;
end
end

function scale=row_factor(M,K)
scale=.01*M^2/K;
end

function [upper,total]=projected_prices(proof,field,F,response,A,mask,first,D,scale,low,B,R,gap)
% Check the complete set of feasible projected assignments by mixed-radix
% enumeration, without reading any optimizer result for omitted rows.
[K,P]=size(F);
M=size(A,1);N=size(mask,1);
J=zeros(K,P,M+N);
eligible=false(K,P);
for s=1:P
    grad=-2*scale*imag(conj(field(:,s)).*response.*A(:,s).');
    sheet=zeros(K,M+N);
    sheet(:,first(:))=grad;
    sheet(:,M+(1:N))=sheet(:,mask(:,s));
    J(:,s,:)=reshape(sheet,K,1,M+N);
    eligible(:,s)=F(:,s)+R*vecnorm(sheet,2,2)+gap+2e-10>=low;
end
support=(reach(eligible,D)+flipud(reach(flipud(eligible),D)))<=B;
indices=proof.subset(:)+1;
assert(all(diff(indices)>0) && min(indices)>=1 && max(indices)<=K)
n=numel(indices);
removed=setdiff(1:K,indices);
sizes=sum(support(indices,:),2);
number=prod(sizes);
assert(number>=1 && number<=1024)
possible=false(number,1);
for trial=0:number-1
    u=trial;
    ok=eligible;
    for j=1:n
        id=indices(j);
        list=find(support(id,:));
        s=list(1+mod(u,sizes(j)));
        u=floor(u/sizes(j));
        ok(id,:)=false;
        ok(id,s)=true;
    end
    w=reach(ok,D);
    possible(trial+1)=min(w(end,:)+D(1,:))<=B;
end
total=nnz(possible);
assert(total==numel(proof.checks))
upper=-inf;
for j=1:total
    part=get_record(proof.checks,j);
    a=part.stops(:)+1;
    w=part.weights(:);
    assert(numel(w)==K && min(w)>=0 && abs(sum(w)-1)<1e-9 && all(w(removed)==0))
    assert(numel(a)==K && min(a)>=1 && max(a)<=P)
    idx=sub2ind(size(F),(1:K)',a);
    assert(all(support(idx)))
    order=[1;a;1];
    assert(sum(D(sub2ind(size(D),order(1:end-1),order(2:end))))<=B)
    code=0;
    for m=n:-1:1
        key=indices(m);
        code=code*sizes(m)+nnz(support(key,1:a(key)-1));
    end
    assert(possible(1+code))
    possible(1+code)=false;
    derivative=reshape(J,K*P,M+N);
    estimate=w'*(F(idx)-low)+R*norm(w'*derivative(idx,:))+gap+2e-10;
    assert(abs(estimate-part.upper)<1e-9)
    upper=max(upper,estimate);
end
assert(~any(possible))
end
