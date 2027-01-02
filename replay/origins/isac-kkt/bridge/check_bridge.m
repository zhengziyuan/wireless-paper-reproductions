function out=check_bridge(root,tablesRoot)
% Independent scalar forward model, using the 61 raw channel columns.
% Run after solve_bridge.py and bridge_results.py. No optimization is run.
if nargin<1, root=fileparts(mfilename('fullpath')); end
if nargin<2, tablesRoot=root; end
restart=fullfile(root,'restart');
hasExtra=~isempty(dir(fullfile(restart,'case-*.json')));
src=fileparts(mfilename('fullpath'));
raw=readmatrix(fullfile(src,'..','..','isac','draws','m4k2.csv'));
assert(isequal(size(raw),[100 61])&&isequal(raw(:,1),(1:100)'))
labels={'h-t','t-h','h-c'};
records=cell(1,3); digital=cell(2,3);
for k=1:3
    records{k}=readtable(fullfile(tablesRoot,['hardware-' labels{k} '.csv']),'VariableNamingRule','preserve');
    assert(height(records{k})==800)
    for b=[0 2]
        file=sprintf('digital-%s-%d.json',labels{k},b);
        digital{1+b/2,k}=jsondecode(fileread(fullfile(tablesRoot,file)));
    end
end
out=struct('stage','native','cases',0,'terminals',0,'restartTerminals',0,'comparisons',0,'digital',0,...
    'pathChecks',0,'twoActive',0,'floorAbove',0,'pythonAbove',0,'floorDisagree',0,...
    'maxFeasibility',0,'maxRate',0,'maxNMSE',0,'maxUtility',0,'maxSingle',0,...
    'maxMirrorBridge',0,'maxMirrorFixed',0,'maxFieldError',0,'maxWitnessDiff',0);
for code=0:35
    data=jsondecode(fileread(fullfile(root,'states',sprintf('case-%02d.json',code))));
    assert(data.number==code&&isequal(data.seeds(:),(1:100)'))
    assert(isequal(size(data.w),[100 4 6 2])&&isequal(size(data.phase),[100 36 2]))
    [b,kind,mirror,limits]=specification(code);
    assert(isequal(data.setup(:)',[2 2 2 b 30 10 limits 0]))
    if isfield(data,'end'), e=data.('end'); else, e=data.xEnd; end
    second=hasExtra && ismember(kind,'HT');
    if second
        sub=jsondecode(fileread(fullfile(restart,sprintf('case-%02d.json',code))));
        assert(sub.number==code&&isequal(sub.seeds(:),(1:100)'))
        assert(isequal(sub.setup,data.setup)&&isequal(size(sub.w),size(data.w)))
        assert(isequal(size(sub.phase),size(data.phase))&&isequal(size(sub.euler),size(data.euler)))
    end
    out.cases=out.cases+1;
    arms=[];
    if ~mirror
        if kind=='H', arms=[1 3]; end
        if kind=='T', arms=2; end
    end
    tables=cell(1,3); aux=cell(1,3);
    for ix=arms
        a=records{ix};
        a=a(a.source==code,:);
        assert(isequal(a.draw,(1:100)'))
        tables{ix}=a;
        q=digital{1+b/2,ix};
        aux{ix}=q([q.source]==code);
        assert(isscalar(aux{ix})&&all(a.other==aux{ix}.other))
    end
    for j=1:100
        w=beam(data.w,j);
        p=complex(data.phase(j,:,1),data.phase(j,:,2));
        r=data.euler(j,:);
        violation=max([0,abs(sum(abs(w).^2,'all')-1),abs(abs(p)-1),...
            abs(r)-deg2rad(repelem(max(limits,0),3))]);
        out.maxFeasibility=max(out.maxFeasibility,violation);
        x=world(raw(j,:),b,r,mirror);
        L=bridge(x,kind);
        target=x.H+(L.*p)*x.G;
        own=objective(w,target);
        assert(own(4)==1)
        out=compare(out,own,[e.rate(j),e.nmse(j),e.utility(j),1]);
        out.terminals=out.terminals+1;
        if second
            w2=beam(sub.w,j);
            p2=complex(sub.phase(j,:,1),sub.phase(j,:,2));
            r2=sub.euler(j,:);
            err=max([0,abs(sum(abs(w2).^2,'all')-1),abs(abs(p2)-1),...
                abs(r2)-deg2rad(repelem(max(limits,0),3))]);
            out.maxFeasibility=max(out.maxFeasibility,err);
            z2=world(raw(j,:),b,r2,mirror);
            y2=objective(w2,z2.H+(bridge(z2,kind).*p2)*z2.G);
            ref2=sub.terminal;
            assert(y2(4)==1&&y2(3)>=own(3)-1e-7)
            out=compare(out,y2,[ref2.rate(j),ref2.nmse(j),ref2.utility(j),1]);
            out.restartTerminals=out.restartTerminals+1;
        end
        if kind=='H' && ~mirror
            rr=r.*[1 1 1 -1 -1 1];
            y=world(raw(j,:),b,rr,true);
            Z=bridge(y,'T');
            assert(isequal(x.active,y.active))
            out.maxMirrorBridge=max(out.maxMirrorBridge,norm(L-Z,'fro'));
            if limits(2)==0
                out.maxMirrorFixed=max(out.maxMirrorFixed,norm(target-y.H-(Z.*p)*y.G,'fro'));
            end
        end
        for k=arms
            row=tables{k}(j,:);
            assert(sum(x.active)==row.active)
            to=upper(labels{k}(3));
            R=bridge(x,to);
            unaltered=x.H+(R.*p)*x.G;
            coeff=sum(conj(R).*L,1);
            fit=p.*exp(1i*angle(coeff));
            out=compare(out,own,triplet(row,'source'));
            out=compare(out,objective(w,unaltered),triplet(row,'fixed'));
            out=compare(out,objective(w,x.H+(R.*fit)*x.G),triplet(row,'align'));
            dig=beam(aux{k}.w,j);
            out.maxFeasibility=max(out.maxFeasibility,abs(sum(abs(dig).^2,'all')-1));
            out=compare(out,objective(dig,unaltered),triplet(row,'digital'));
            out.digital=out.digital+1;
            out.comparisons=out.comparisons+1;
            errors=[norm((L.*p)*x.G,'fro')-row.field_norm,...
                norm(((L-R).*p)*x.G,'fro')-row.unchanged,...
                norm((L.*p-R.*fit)*x.G,'fro')-row.aligned,...
                norm((L-R).*p,'fro')-row.bridge_before,...
                norm(L.*p-R.*fit,'fro')-row.bridge_after];
            out.maxFieldError=max([out.maxFieldError,abs(errors)]);
            for h=1:2
                u=bridge(x,kind,h); v=bridge(x,to,h);
                % Use the direct element response ratio on single rays.
                q=p;
                if x.active(h)
                    factor=x.D(:,h)./conj(x.D(:,h));
                    if kind=='H', factor=conj(factor);end
                    if to=='C',factor=factor*exp(2i*x.center(h));end
                    q=p.*factor.';
                end
                out.maxSingle=max(out.maxSingle,norm((u.*p-v.*q)*x.G,'fro'));
                out.pathChecks=out.pathChecks+1;
            end
            if all(x.active)
                out.twoActive=out.twoActive+1;
                [value,scale]=witness(L,R,p,x.G);
                flag=value>1e-6*scale;
                ref=row.floor>1e-6*scale;
                out.floorAbove=out.floorAbove+flag;
                out.pythonAbove=out.pythonAbove+ref;
                out.floorDisagree=out.floorDisagree+(flag~=ref);
                out.maxWitnessDiff=max(out.maxWitnessDiff,abs(value-row.floor)/scale);
                assert(value<=min(row.aligned,row.unchanged)+1e-7*scale)
            end
        end
    end
end
assert(out.terminals==3600 && out.comparisons==2400 && out.pathChecks==4800)
assert(out.restartTerminals==2400*hasExtra)
assert(out.digital==2400 && out.maxFeasibility<1e-8)
assert(max([out.maxSingle,out.maxMirrorFixed,out.maxMirrorBridge])<1e-8)
assert(max([out.maxRate,out.maxNMSE,out.maxUtility,out.maxFieldError])<1e-6)
end

function [b,t,mirror,limits]=specification(code)
b=2*(code<18);
j=mod(code,18);
mirror=ismember(j,12:15);
if j<12
    tags='HTC'; t=tags(1+mod(j,3));
    limits=[90*(j<6),90*(mod(j,6)<3)];
elseif j<16
    tags='HT'; t=tags(1+mod(j,2));
    limits=[90*(j<14),90];
else
    t='N'; limits=[90*(j==16),-1];
end
end

function y=beam(data,i)
y=reshape(complex(data(i,:,:,1),data(i,:,:,2)),4,6);
end

function x=world(z,b,r,mirror)
taps=reshape(z(50:57),4,2).';
BS=direction(taps(:,1:2));
RS=direction(taps(:,3:4));
if mirror, RS(:,1:2)=-RS(:,1:2); end
x.gain=.05*complex(z(58:59),z(60:61));
x.center=(20*pi*10)*RS(:,1).';
[x.H,x.B,b1]=side(z(18:33),.05,2,b,r(1:3),0,BS);
[x.G,x.D,b2]=side(z(34:49),.005,6,b,r(4:6),10,RS);
x.active=b1 & b2;
end

function u=direction(z)
a=(z(:,1)-.5)*2*pi;
e=(z(:,2)-.5)*(2*pi/3);
u=[cos(a).*cos(e),sin(a).*cos(e),sin(e)];
end

function [F,D,open]=side(t,scale,m,b,r,shift,extra)
persistent grid
if isempty(grid)
    [el,az]=ndgrid(-45:18:45,-180:36:180);
    grid=[cosd(el(:)).*cosd(az(:)),cosd(el(:)).*sind(az(:)),sind(el(:))];
end
q=reshape(t,8,2).';
rays=direction(reshape(q(:,1:4).',2,4).');
v=[rays;grid;extra];
s=sin(r); c=cos(r);
Rx=[1 0 0;0 c(1) -s(1);0 s(1) c(1)];
Ry=[c(2) 0 s(2);0 1 0;-s(2) 0 c(2)];
Rz=[c(3) -s(3) 0;s(3) c(3) 0;0 0 1];
R=Rx*Ry*Rz;
line=((0:m-1)-(m-1)/2)*.05;
[i,j]=ndgrid(line,line);
pos=[i(:),j(:),zeros(m*m,1)]*R.'+[shift 0 0];
z=v*R(:,3);
amp=sqrt(2*(b+1))*double(z>0);
if b==2, amp=amp.*max(0,z);end
packet=exp(20i*pi*(pos*v.')).*amp.';
gain=scale*complex(q(:,5:6),q(:,7:8));
users=[packet(:,1:2)*gain(1,:).',packet(:,3:4)*gain(2,:).'];
F=[users,packet(:,5:end-2)]; D=packet(:,end-1:end);
open=z(end-1:end)>0;
end

function B=bridge(x,t,which)
if nargin<3, which=1:2; end
a=x.gain;
if t=='C',a=a.*exp(-2i*x.center);end
if t=='N',a(:)=0;end
full=x.B(:,which).*a(which);
if t=='H',B=full*x.D(:,which)';else,B=full*x.D(:,which).';end
end

function info=objective(w,F)
P=abs(F'*w).^2;
rate=log2(1+P(1,1)/(.001+sum(P(1,2:6))))+...
    log2(1+P(2,2)/(.001+sum(P(2,[1,3:6]))));
a=sum(P(3:end,:),2);
mask=zeros(66,1);
% azimuth 36, elevation 27 and azimuth 144, elevation 9
mask([6*6+5,9*6+4])=1;
overlap=a.'*mask;
t=a.'*a;
scale=0;
if t>0,scale=overlap/t;end
loss=sum((a*scale-mask).^2)/2;
info=[rate,loss,rate-10*loss,double(overlap>1e-14&&t>1e-20&&scale>0)];
end

function v=triplet(a,prefix)
v=[a.([prefix '_rate']),a.([prefix '_nmse']),a.([prefix '_utility']),a.([prefix '_ok'])];
end

function out=compare(out,a,b)
assert(a(4)==b(4)&&all(isfinite([a b])))
d=abs(a-b);
out.maxRate=max(out.maxRate,d(1));
out.maxNMSE=max(out.maxNMSE,d(2));
out.maxUtility=max(out.maxUtility,d(3));
end

function [lo,scale]=witness(L,R,p,G)
y=reshape((L.*p)*G,[],1);
A=reshape(reshape(R,[4 1 36]).*reshape(G.',[1 68 36]),[],36);
scale=max(1,norm(y));
[U,D,~]=svd(A,'econ');
col=diag(D)>1e-10*D(1,1);
z=y-U(:,col)*(U(:,col)'*y);
lo=0;
if norm(z)>1e-10*norm(y)
    z=z/norm(z);
    lo=max(0,real(z'*y)-sum(abs(A'*z)));
end
end
