function out=check_follow(folder,source,tables)
% Scalar physical audit of all cold and extra-start commands at each budget.
% No optimizer or archived figure data are used in this check.
here=fileparts(mfilename('fullpath'));
if nargin<1, folder=here; end
if nargin<2, source=fileparts(here); end
if nargin<3, tables=folder; end
raw=readmatrix(fullfile(here,'..','..','..','isac','draws','m4k2.csv'));
assert(isequal(size(raw),[100 61])&&isequal(raw(:,1),(1:100)'))
book=readtable(fullfile(tables,'registered.csv'),'VariableNamingRule','preserve');
assert(height(book)==6000)
idx=0;
spans=[0 12;12 18;18 20;20 30;30 32;32 36];
changed=cell(36,2,100);
for j=1:size(spans,1)
    name=sprintf('updates-%02d-%02d.json',spans(j,1),spans(j,2));
    items=jsondecode(fileread(fullfile(folder,name)));
    for n=1:numel(items)
        row=items(n);
        assert(ismember(row.id,spans(j,1):spans(j,2)-1))
        assert(isempty(changed{row.id+1,row.family+1,row.draw}))
        changed{row.id+1,row.family+1,row.draw}=row;
    end
end
face=jsondecode(fileread(fullfile(folder,'contacts.json')));
for j=1:numel(face)
    i=face(j).id+1; k=face(j).family+1; d=face(j).draw;
    assert(~isempty(changed{i,k,d})&&~changed{i,k,d}.rescue.passed)
    changed{i,k,d}.rescue=face(j).retained;
end
out=struct('stage','native','cases',0,'cold',0,'restart',0,'selected',0,...
    'count',0,'direct',0,'H',0,'T',0,'C',0,'probePairs',0,'probeDisagree',0,...
    'maxProbeGap',0,'minProbeMargin',inf,'maxFieldEnergyDiff',0,'maxBudgetDrop',0,...
    'minOverlap',inf,'maxFeasibility',0,'maxRate',0,'maxNMSE',0,'maxUtility',0);
out.probeRows=struct('id',{},'family',{},'draw',{},'level',{},'python',{},'native',{},'trials',{});
for id=0:35
    [b,sign,mirror,limits]=specification(id);
    for family=0:double(ismember(sign,'HT'))
        if family
            tag='restart';
        else
            tag='states';
        end
        records=jsondecode(fileread(fullfile(source,tag,sprintf('case-%02d.json',id))));
        assert(records.number==id&&isequal(records.seeds(:),(1:100)'))
        assert(isequal(records.setup(:)',[2 2 2 b 30 10 limits 0]))
        if family
            q=records.terminal;
            out.restart=out.restart+100;
        else
            if isfield(records,'end'), q=records.('end'); else, q=records.xEnd;end
            out.cold=out.cold+100;
        end
        out.cases=out.cases+1;
        for j=1:100
            idx=idx+1;
            assert(book.id(idx)==id&&book.family(idx)==family&&book.draw(idx)==j)
            ctrl=changed{id+1,family+1,j};
            has=~isempty(ctrl);
            assert(has==logical(book.selected(idx)))
            out.selected=out.selected+has;
            last=-inf;
            for level=0:2
                target=[];
                if has
                    if level==0, target=ctrl.initial; end
                    if level==1, target=ctrl.matched; end
                    if level==2, target=ctrl.rescue; end
                end
                if has && level>0
                    w=complex(target.w(:,:,1),target.w(:,:,2));
                    p=complex(target.phase(:,1),target.phase(:,2)).';
                    r=target.euler(:).';
                else
                    w=beam(records.w,j);
                    p=complex(records.phase(j,:,1),records.phase(j,:,2));
                    r=records.euler(j,:);
                end
                bounds=deg2rad(repelem(max(limits,0),3));
                violation=max([0,abs(sum(abs(w).^2,'all')-1),abs(abs(p)-1),abs(r)-bounds]);
                out.maxFeasibility=max(out.maxFeasibility,violation);
                [z,clearance]=value(raw(j,:),b,r,mirror,sign,w,p);
                assert(z(4)==1&&isfinite(clearance))
                if level==0
                    y=[q.rate(j),q.nmse(j),q.utility(j)];
                elseif level==1
                    y=[book.matched_rate(idx),book.matched_nmse(idx),book.matched_utility(idx)];
                else
                    y=[book.extra_rate(idx),book.extra_nmse(idx),book.extra_utility(idx)];
                end
                assert(all(isfinite([z y])))
                d=abs(z(1:3)-y);
                out.maxRate=max(out.maxRate,d(1));
                out.maxNMSE=max(out.maxNMSE,d(2));
                out.maxUtility=max(out.maxUtility,d(3));
                out.minOverlap=min(out.minOverlap,z(5));
                out.maxBudgetDrop=max(out.maxBudgetDrop,last-z(3));
                last=z(3);
                out.count=out.count+1;
                if sign=='N', out.direct=out.direct+1; else, out.(sign)=out.(sign)+1;end
                if has
                    assert(max(abs(z(1:3)-[target.rate,target.nmse,target.utility]))<1e-7)
                    diff=abs(z(5)-target.overlap)/max(1e-14,abs(z(5)));
                    out.maxFieldEnergyDiff=max(out.maxFieldEnergyDiff,diff);
                    gains=zeros(1,2);
                    samples=[];
                    for a=find(bounds>0)
                        t=[2e-7,deg2rad(.01)];
                        for k=1:2
                            for epsilon=[-t(k),t(k)]
                                trial=r;
                                trial(a)=min(bounds(a),max(-bounds(a),trial(a)+epsilon));
                                [h,margin]=value(raw(j,:),b,trial,mirror,sign,w,p);
                                samples(end+1,:)=[a k epsilon h(3)-z(3) h(4) margin];
                                if b==0, out.minProbeMargin=min(out.minProbeMargin,abs(margin-1e-9));end
                                if h(4) && (b~=0||margin>1e-9)
                                    gains(k)=max(gains(k),h(3)-z(3));
                                end
                            end
                        end
                    end
                    expect=[target.small,target.large];
                    out.maxProbeGap=max(out.maxProbeGap,max(abs(gains-expect)));
                    out.probePairs=out.probePairs+1;
                    out.probeDisagree=out.probeDisagree+sum((gains>1e-6)~=(expect>1e-6));
                    if max(abs(gains-expect))>1e-8||any((gains>1e-6)~=(expect>1e-6))
                        out.probeRows(end+1)=struct('id',id,'family',family,'draw',j,...
                            'level',level,'python',expect,'native',gains,'trials',samples);
                    end
                end
            end
        end
    end
end
assert(idx==6000&&out.count==18000&&out.cases==60)
assert(out.cold==3600&&out.restart==2400&&out.direct==1200)
assert(out.H==7200&&out.T==7200&&out.C==2400)
assert(out.selected==nnz(~cellfun(@isempty,changed))&&out.probePairs==3*out.selected)
assert(out.maxFeasibility<1e-9&&out.maxBudgetDrop<1e-7)
assert(max([out.maxRate,out.maxNMSE,out.maxUtility])<1e-7)
if isinf(out.minProbeMargin),out.minProbeMargin=[];end
end

function [z,margin]=value(raw,b,r,mirror,sign,w,p)
x=world(raw,b,r,mirror);
if sign=='N'
    F=x.H;
    margin=min(abs(x.u(1:end-2)));
else
    F=x.H+(bridge(x,sign).*p)*x.G;
    margin=min(abs([x.u;x.v]));
end
z=objective(w,F);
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
[x.H,x.B,b1,x.u]=side(z(18:33),.05,2,b,r(1:3),0,BS);
[x.G,x.D,b2,x.v]=side(z(34:49),.005,6,b,r(4:6),10,RS);
x.active=b1 & b2;
end

function u=direction(z)
a=(z(:,1)-.5)*2*pi;
e=(z(:,2)-.5)*(2*pi/3);
u=[cos(a).*cos(e),sin(a).*cos(e),sin(e)];
end

function [F,D,open,z]=side(t,scale,m,b,r,shift,extra)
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
info=[rate,loss,rate-10*loss,double(overlap>1e-14&&t>1e-20&&scale>0),overlap];
end
