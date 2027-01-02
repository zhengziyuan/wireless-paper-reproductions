function out=check_probability(folder)
%CHECK_PROBABILITY Compare a continuous schedule with two assignments.
if nargin==0,folder=fullfile(fileparts(mfilename('fullpath')),'probability');end
files=dir(fullfile(folder,'h*.json'));
seen=false(5,200);
peak=0;gradpeak=0;states=0;inner=zeros(1,3);zero=0;
final=zeros(1,3);earlier=0;
list={'rounded','exact','retained'};tags='GIL';
for i=1:numel(files)
    b=jsondecode(fileread(fullfile(folder,files(i).name)));
    h=b.rows;w=2*(10-h);m=10*h;n=5*w;k=8;
    assert(h>=5 && h<=9 && m+n==100 && b.error<2e-6)
    ids=b.first+1:b.last;
    assert(~any(seen(10-h,ids)) && numel(b.records)==numel(ids))
    seen(10-h,ids)=true;
    alpha=linspace(-pi/3,pi/3,k)';
    [col,row]=ndgrid(0:9,0:h-1);
    A=exp(1i*pi*sin(pi/4)*(cos(alpha)*col(:)'+sin(alpha)*row(:)'));
    num=(h-4)*(11-w);
    choices=zeros(3,numel(ids));
    pop=zeros(1,40);accepted=pop;steps=pop;calls=pop;
    exits=zeros(3,40);
    for j=1:numel(ids)
        r=b.records(j);
        assert(r.seed==ids(j)-1)
        choices(:,j)=[r.last.rounded;r.last.exact;r.retained];
        assert(r.retained+1e-8>=max(r.initial,r.last.exact))
        assert(r.last.exact+1e-8>=max(r.last.continuous,r.last.rounded))
        if num==1
            assert(abs(r.last.exact-r.last.continuous)<1e-8 && ...
                   abs(r.last.exact-r.last.rounded)<1e-8)
        end
        if r.stop, t=r.stop; else, t=40; end
        last=t-(r.stop>0);
        assert(1<=last && last<=t && t<=40 && r.last_stage==last)
        assert(r.stage>=0 && r.stage<=last && r.zero>=0 && r.zero<=t)
        assert(r.mu==temp(last) && r.retained_mu==temp(r.stage))
        trace=char(r.exit_trace); trace=trace(:)';
        st=r.step_trace(:)'; ca=r.call_trace(:)'; normlog=r.norm_trace(:)';
        exactlog=r.exact_trace(:)'; soft=r.smooth_trace(:)';
        assert(all([numel(trace),numel(st),numel(ca),numel(normlog),...
               numel(exactlog),numel(soft)]==t) && all(ismember(trace,tags)))
        assert(all(isfinite([soft,exactlog,normlog])) && all(normlog>=0))
        % Python tests the strict increase on the original binary64 data.
        % Allow for a final decimal conversion rounding in this independent check.
        assert(all(diff(soft(1:last))>=-1e-10))
        if r.stop, assert(soft(end)<=soft(end-1)+1e-10); end
        assert(all(soft<=exactlog+1e-8) && abs(soft(last)-r.last.smooth)<1e-8)
        candidates=[r.initial,exactlog(1:last)];
        assert(abs(max(candidates)-r.retained)<1e-8 && ...
               abs(candidates(1+r.stage)-r.retained)<1e-8)
        assert(abs(exactlog(last)-r.last.exact)<1e-8)
        assert(tags(1+r.last_exit)==trace(last))
        if r.stage
            assert(tags(1+r.retained_exit)==trace(r.stage))
        else
            assert(r.retained_exit==-1)
        end
        assert(all(normlog(trace=='G')<=1e-6+1e-15) && ...
               all(normlog(trace~='G')>=1e-6-1e-15))
        assert(all(st>=0 & st<=100) && sum(st)==r.steps && sum(ca)==r.calls)
        assert(all(st(trace=='I')==100) && all(st(trace=='L')<100))
        retry=40*(trace=='L');
        assert(all(ca>=1+2*st+retry & ca<=1+41*st+retry))
        bins=double(tags(:)==trace);
        assert(isequal(sum(bins,2),r.exits(:)))
        inner=inner+r.exits(:)';
        final(r.last_exit+1)=final(r.last_exit+1)+1;
        zero=zero+(r.zero>0);
        earlier=earlier+(r.stage<last);
        pop(1:t)=pop(1:t)+1;
        accepted(1:last)=accepted(1:last)+1;
        steps(1:t)=steps(1:t)+st;
        calls(1:t)=calls(1:t)+ca;
        exits(:,1:t)=exits(:,1:t)+bins;
    end
    assert(numel(b.history)==nnz(pop))
    for t=1:numel(b.history)
        entry=b.history(t);
        assert(entry.stage==t && entry.mu==temp(t) && entry.n==pop(t))
        assert(entry.accepted==accepted(t) && entry.steps==steps(t) && entry.calls==calls(t))
        assert(isequal(entry.exit(:),exits(:,t)))
    end
    for ix=1:3
        s=b.selected.(list{ix});
        loc=find(ids==s.seed+1);
        assert(isscalar(loc) && max(choices(ix,:))-choices(ix,loc)<1e-8)
        rec=b.records(loc);
        assert(s.seed==rec.seed && s.mu==temp(s.stage))
        if ix==3
            assert(s.stage==rec.stage && s.exit==rec.retained_exit)
        else
            assert(s.stage==rec.last_stage && s.exit==rec.last_exit)
        end
        if s.stage
            assert(abs(s.metrics.smooth-rec.smooth_trace(s.stage))<1e-8)
        end
        a=s.phi(:,1)+1i*s.phi(:,2);d=s.theta(:,1)+1i*s.theta(:,2);
        assert(max(abs([a;d]-exp(1i*s.angles(:))))<1e-11)
        assert(numel(a)==m && numel(d)==n && max(abs(abs([a;d])-1))<1e-12)
        y=reshape(s.y,k,num);
        X=.25*y.^2;
        assert(max(abs(sum(X,2)-1))<1e-12)
        z=zeros(m,num);j=0;
        coord=reshape(1:m,10,h);cells=zeros(n,num);
        for dr=0:h-5
            for dc=0:10-w
                j=j+1;
                v=reshape(a,10,h);
                rr=1+dr:5+dr;cc=1+dc:w+dc;
                v(cc,rr)=v(cc,rr).*reshape(d,w,5);
                z(:,j)=v(:);
                cells(:,j)=reshape(coord(cc,rr),[],1);
            end
        end
        H=A*z;
        G=abs(H).^2;
        p=sum(G.*X,2);
        ra=sub2ind([k,num],(1:k)',1+s.rounded(:));
        ex=sub2ind([k,num],(1:k)',1+s.exact(:));
        assert(max(abs(X(ra)-max(X,[],2)))<1e-10 && max(abs(G(ex)-max(G,[],2)))<1e-8)
        x=[min(G(ra)),min(G(ex)),min(p),min(p)-s.mu*log(sum(exp((min(p)-p)/s.mu)))];
        b0=s.metrics;
        raw=s.powers(:);
        assert(max(abs(raw-p))<1e-8)
        soft=exp((min(raw)-raw)/s.mu);
        weights=s.weights(:);
        assert(all(weights>=0) && abs(sum(weights)-1)<1e-12)
        roundoff=8*eps(max(1,max(raw)))/s.mu;
        assert(max(abs(weights-soft/sum(soft)))<1e-12+roundoff)
        % A direct dense derivative at the checked soft-min weights
        % isolates actual gradient errors from cancellation at tiny mu.
        perCell=-2*imag((A.'*((weights.*X).*conj(H))).*z);
        first=sum(perCell,2);
        second=zeros(n,1);
        for j=1:num
            second=second+perCell(cells(:,j),j);
        end
        tilt=.5*y.*weights.*(G-p);
        g=norm([first;second;tilt(:)]);
        gradpeak=max(gradpeak,abs(g-b0.gradient));
        peak=max([peak,abs(x-[b0.rounded,b0.exact,b0.continuous,b0.smooth]),...
                  abs(x(min(ix,2))-max(choices(ix,:)))]);
        assert(x(2)+1e-9>=max(x(1),x(3)))
        states=states+1;
    end
end
assert(peak<1e-7 && gradpeak<1e-7 && all(seen(:)))
out=struct('states',states,'starts',nnz(seen),'error',peak,'gradient_error',gradpeak,...
           'inner',inner,'final',final,'earlier',earlier,'zero',zero);
end


function mu=temp(stage)
mu=max(1e-6,10*2^(1-max(1,stage)));
end
