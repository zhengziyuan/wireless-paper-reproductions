function out=check_contrast(folder)
%CHECK_CONTRAST Recompute every selected echo and its strongest rival.
if nargin==0,folder=fullfile(fileparts(mfilename('fullpath')),'contrast');end
files=dir(fullfile(folder,'path-*.json'));
assert(~isempty(files))
[c,r]=ndgrid(0:19,0:19);
[c2,r2]=ndgrid(0:15,0:15);
[az,pol]=ndgrid([0 45 90],[30 50 70]);
peak=0; pairs=0;
for b=1:2
    if b==1,n=60;else,n=121;end
    [a,e]=ndgrid(linspace(0,90,n),linspace(30,70,n));
    x=[az(:);a(:)]; y=[pol(:);e(:)];
    phase=sind(y).*(cosd(x)*r(:)'+sind(x)*c(:)');
    A=exp(2i*pi*phase/3);
    for f=1:numel(files)
        q=jsondecode(fileread(fullfile(folder,files(f).name)));
        phi=reshape(q.phi,[],2)*[1;1i];
        theta=reshape(q.theta,[],2)*[1;1i];
        if b==1,record=q.point;else,record=q.dense;end
        assert(isequal(record.slots,q.point.slots))
        V=complex(zeros(400,25));
        for j=0:24
            t=phi;
            cells=1+20*(r2(:)+floor(j/5))+c2(:)+mod(j,5);
            t(cells)=phi(cells).*theta;
            V(:,1+j)=t;
        end
        assert(max(abs(abs(V)-1),[],'all')<1e-10)
        S=10^(-7.388)*abs(A*V).^4;
        for k=1:9
            ix=abs(x-x(k))>22.5 | abs(y-y(k))>10;
            ix(1:9)=(1:9)~=k;
            rivals=S(ix,:);
            ratios=S(k,:)./(rivals+1e-12);
            val=min(ratios,[],1);
            j=1+record.slots(k);
            rival=1+record.strongest(k);
            assert(ix(rival))
            mu=10/8192;
            soft=val-mu*log(sum(exp((val-ratios)/mu),1));
            err=[abs(val(j)-record.ratio(k)),abs(soft(j)-record.soft(k)),...
                abs(S(k,j)-record.desired(k)),abs(max(rivals(:,j))-S(rival,j)),...
                abs(max(rivals(:,j))-record.off_axis(k)),...
                max(abs(S(1:9,j)-record.target_power(k,:)'))];
            if b==1,err(end+1)=abs(max(val)-val(j));end %#ok<AGROW>
            peak=max([peak err]);pairs=pairs+numel(ratios);
        end
        assert(abs(min(record.ratio)-record.min_ratio)<1e-8)
    end
end
assert(peak<1e-7)
out=struct('designs',numel(files),'grids',2,'evaluations',pairs,'max_error',peak);
end
