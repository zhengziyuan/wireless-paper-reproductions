function out=check_legacy(input)
% Independent replay of numeric MATLAB v5 arrays exported by read_legacy.py.
data=load(input);
out=cell(numel(fieldnames(data)),1);
for i=1:numel(out)
    x=data.(sprintf('case%d',i));
    [ks,err1]=recover(x.H_rician,x.H_LOS,x.H_rayleigh.');
    [kg,err2]=recover(x.r_rician,x.r_LOS,x.r_rayleigh);
    assert(err1<1e-10 && err2<1e-10 && x.K+x.U==x.J)
    assert(norm(x.G_beam.*x.H_rician-x.H_StG,'fro')<1e-9)
    J=x.J;K=x.K;
    H=x.H_StG(1:J,:);
    for u=1:x.U
        H(K+u,:)=H(K+u,:)+x.cas_PL*x.phi*diag(x.r_rician(u,:))*x.H_StG(J+1:end,:);
    end
    channel=max(abs(H-x.H_init),[],'all');
    phase=max(abs(abs(x.phi)-1));
    r=struct('sat',ks,'ground',kg,'errors',[err1 err2 channel phase],'beam',[], ...
             'counts',zeros(1,3),'widths',zeros(1,3),'totals',zeros(1,4));
    if isfield(x,'W') && all(isfinite(x.W),'all')
        power=0; rate=0; margin=Inf;
        for u=1:J
            wu=x.W(u,:).';
            power=power+real(wu'*wu);
            rest=[1:u-1 u+1:J];
            level=abs(H(u,:)*wu)^2 / (1+norm(x.W(rest,:)*H(u,:).')^2);
            if u<=K
                margin=min(margin,level-x.Upsilon(u));
            else
                rate=rate+log2(1+level);
            end
        end
        r.beam=[power margin rate abs(rate-x.capacity_record(end,end))];
    end
    labels={'capacity_record','capacity_record_NoRIS','capacity_record_RandomRIS'};
    for j=1:3
        if ~isfield(x,labels{j}) || isempty(x.(labels{j})),continue,end
        y=x.(labels{j});
        assert(isreal(y) && all(isfinite(y),'all'))
        r.counts(j)=size(y,1);
        r.widths(j)=size(y,2);
        if j==1
            assert(size(y,2)==2*x.iterations)
            r.totals(1)=sum(y(:,40));
            if x.iterations==100, r.totals(2)=sum(y(:,200));end
        else
            r.totals(j+1)=sum(y(:,end));
        end
    end
    out{i}=r;
end
end

function [value,residual]=recover(channel,los,scatter)
A=[real(los(:)) real(scatter(:));imag(los(:)) imag(scatter(:))];
B=[real(channel(:));imag(channel(:))];
t=(A.'*A)\(A.'*B);
assert(min(t)>0)
value=(t(1)/t(2))^2;
residual=norm(B-(A*[sqrt(value);1])/sqrt(1+value),Inf);
end
