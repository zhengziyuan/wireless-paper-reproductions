function out=check_pairs()
%CHECK_PAIRS Rebuild downlinks under matched MRT and ZF policies, in base MATLAB.
% All inputs are within the MA package. All channel indexing is one-based here.
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
geo=packet(root,'inputs/geometry');
a=packet(root,'inputs/fields-00');
b=packet(root,'inputs/fields-25');
scatter=cat(1,complex(a.real,a.imag),complex(b.real,b.imag));
assert(isequal(size(scatter),[50,10,8,7]))
initial=packet(root,'second_stage');
contact=packet(root,'contacts');
extra=packet(root,'loading-repairs');
layouts=readtable(fullfile(folder,'per-layout.csv'),'TextType','string');
contrasts=readtable(fullfile(folder,'contrasts.csv'),'TextType','string');
keys=unique(layouts.key,'stable');
assert(numel(keys)==61 && height(layouts)==3050 && height(contrasts)==64)
assert(isequal(sort(keys),unique(contrasts.key)))
sides={'fixed','mobile'};
rules={'proportional','mrt','equal','zf'};
labels=[rules {'mixed_mrt','mixed_zf'}];
delta=zeros(1,7);
states=0;retouched=0;most=0;
for j=1:numel(keys)
    name=char(keys(j));
    released=packet(root,['refined/' name]);
    n=released.setup.n;
    m=released.setup.m;
    k=released.setup.kappa;
    P=released.setup.power;
    reuse=isfile(fullfile(root,'loading',[name '.json']));
    if reuse
        q=packet(root,['loading/' name]);
        assert(P==1)
    else
        q=packet(folder,['powers/' name]);
    end
    assert(strcmp(name,q.key) && strcmp(name,released.key))
    fixed=.5*[mod((0:n-1)',n/2)-(n/2-1)/2,floor((0:n-1)'/(n/2))-.5];
    pos.MRT=released.MRT.positions;
    pos.ZF=released.ZF.positions;
    for subset={initial.rows,contact.rows}
        for a=1:numel(subset{1})
            v=one(subset{1},a);
            if v.certified && strcmp(v.key,name)
                pos.(v.mode)(v.layout+1,:,:)=reshape(v.variable,1,n,2);
            end
        end
    end
    lev=layouts(layouts.key==keys(j),:);
    panel=contrasts(contrasts.key==keys(j),:);
    assert(height(lev)==50 && all(lev.layout==(0:49)'))
    assert(all(abs(panel.power-P)<1e-12) && all(abs(panel.kappa-k)<1e-10))
    measured=zeros(2,4,50);
    for side=1:2
        s=sides{side};
        z=q.(s);
        candidates=z.amplitude;
        ids=logical(z.selected(:));
        assert(numel(ids)==500)
        candidates(ids,:)=z.support(ids,:);
        count=0;
        if reuse
            for a=1:numel(extra)
                v=one(extra,a);
                if strcmp(v.key,name)&&strcmp(v.location,s)
                    candidates(v.slot+1,:)=v.power(:).';
                    count=count+1;
                end
            end
        else
            for a=1:numel(z.changes)
                v=one(z.changes,a);
                candidates(v.id+1,:)=v.power(:).';
                count=count+1;
            end
        end
        assert(all(panel.([s '_repairs'])==count))
        retouched=retouched+count;
        for g=1:50
            u=reshape(geo.folded(g,1:m,:),m,2);
            gain=reshape(geo.gain(g,1:m),1,m);
            if side==1
                mrt=fixed;zf=fixed;
            else
                mrt=reshape(pos.MRT(g,:,:),n,2);
                zf=reshape(pos.ZF(g,:,:),n,2);
            end
            carrier=exp(2i*pi*mrt*u.').*sqrt(k*gain);
            other=exp(2i*pi*zf*u.').*sqrt(k*gain);
            averages=zeros(10,4);
            for i=1:10
                noise=reshape(scatter(g,i,1:n,1:m),n,m);
                H=(carrier+noise)*sqrt(P/(k+1));
                B=(other+noise)*sqrt(P/(k+1));
                d=sum(abs(H).^2);
                simple=d(:)/sum(d);
                select=candidates((g-1)*10+i,:).';
                assert(all(select>=0) && abs(sum(select)-1)<1e-8)
                D=H./sqrt(d);
                [v,gap]=receive(H,D,select);
                averages(i,1:2)=[receive(H,D,simple),v];
                most=max(most,gap);
                % Full-column QR produces the minimum-norm right inverse
                % of B'. Normalize its columns before allocating power.
                [Q,R]=qr(B,0);
                C=Q/R';
                c=sum(abs(C).^2);
                A=C./sqrt(c);
                w=water(c);
                averages(i,3:4)=[receive(B,A,ones(m,1)/m),receive(B,A,w)];
                delta(1)=max(delta(1),norm(B'*C-eye(m),'fro'));
                delta(2)=max(delta(2),abs(sum(w)-1));
                delta(3)=max(delta(3),max(averages(i,[1 3])-averages(i,[2 4])));
                delta(4)=max(delta(4),abs(averages(i,4)-sum(log2(1+w./c(:)))));
                states=states+1;
            end
            measured(side,:,g)=mean(averages);
        end
        for k0=1:4
            field=[s '_' rules{k0}];
            y=reshape(measured(side,k0,:),50,1);
            delta(5)=max(delta(5),max(abs(y-lev.(field))));
            delta(6)=max(delta(6),max(abs(mean(y)-panel.(field))));
        end
    end
    for i=1:6
        fixed_id=[1 2 3 4 2 4];
        moving_id=[1 2 3 4 1 3];
        y=reshape(measured(2,moving_id(i),:)-measured(1,fixed_id(i),:),50,1);
        err=[abs(mean(y)-panel.(labels{i}));abs(std(y)/sqrt(50)-panel.([labels{i} '_se']))];
        delta(7)=max(delta(7),max(err));
    end
end
assert(states==61000 && most<=1e-5 && max(delta)<1e-7)
out=struct('cases',numel(keys),'states',states,'updates',retouched,'gap',most,'errors',delta);
end

function [v,gap]=receive(H,D,p)
W=D.*sqrt(p.');
assert(abs(norm(W,'fro')^2-1)<1e-8)
F=abs(H'*W).^2;
gain=abs(H'*D).^2;
leak=gain-diag(diag(gain));
I=1+sum(F-diag(diag(F)),2);
target=diag(F);
v=sum(log2(1+target./I));
df=sum(gain./(target+I)-leak./I,1)/log(2);
gap=max(df)-df*p;
end

function p=water(c)
s=sort(c(:));
for k=numel(s):-1:1
    a=(1+sum(s(1:k)))/k;
    if a>=s(k),break,end
end
p=max(a-c(:),0);
end

function q=packet(folder,k)
q=jsondecode(fileread(fullfile(folder,[k '.json'])));
end

function q=one(z,i)
if iscell(z),q=z{i};else,q=z(i);end
end
