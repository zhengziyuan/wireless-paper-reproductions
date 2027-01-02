function [H,G,B,t,input,law]=channel_bank(panel,index,ids)
%CHANNEL_BANK Shared instantaneous channels. ids contain zero-based draw numbers.
% Reconstruct the waves from Cartesian coordinates in metres.
if nargin<3,ids=0:999;end
assert(~isempty(ids) && all(ids>=0 & ids<1000 & fix(ids)==ids))
dir=fileparts(mfilename('fullpath'));
bank=jsondecode(fileread(fullfile(dir,'instant-inputs.json')));
amplitude=.2;
model='';
if startsWith(panel,'physical-')
    model=extractAfter(panel,'physical-');
    axis_index=index;
    panel='4b';index=6;
    if ismember(model,{'wide','scale'}),panel='4a';end
    if ismember(model,{'4a','4b','0db'}),index=axis_index;end
    if strcmp(model,'8b'),index=1;end
end
switch panel
    case '4a', assert(ismember(index,1:6)), layout=index-1; beta=15;
    case '4b', assert(ismember(index,1:6)), layout=index+5; beta=99;
    case '7', assert(ismember(index,[10 20])), layout=11; beta=10^(index/10);
    case '8a', assert(ismember(index,0:8)), layout=11; beta=2^index;
    case '8b', assert(ismember(index,0:7)), layout=12; beta=2^index;
    case '9'
        assert(ismember(index,1:7))
        % Retrieve the recorded geometry using the amplitude field.
        beta=15; amplitude=index/28;found=[];
        for j=1:numel(bank.records)
            row=getrow(bank.records,j);
            if row.parameters.M==20 && abs(row.parameters.cas_PL-amplitude)<1e-14
                found(end+1)=row.layout; %#ok<AGROW>
            end
        end
        layout=unique(found);assert(isscalar(layout))
    otherwise, error('Unknown configuration')
end
data=getrow(bank.layouts,layout+1);
for i=1:numel(bank.records)
    r=getrow(bank.records,i);
    if r.layout==layout,break,end
end
assert(r.layout==layout)
p=r.parameters; u=p.U; m=p.M;
assert(p.K+u==16 && p.P_T==25 && p.protected==2 && p.ground==1 && abs(p.cas_PL-amplitude)<1e-14)
if ~isempty(model)
    assert(m==25)
    if strcmp(model,'scale')
        assert(ismember(axis_index,1:7))
        amplitude=0.2*axis_index/7;
    else
        L=7;
        switch model
            case '0db', db=0;
            case '4a', db=10;
            case '4b', db=20;
            case {'8a','8b'}, db=3*axis_index;
            case {'9','wide'}, db=12;L=axis_index;
            otherwise, error('Physical panel')
        end
        assert(ismember(L,1:7))
        p.P_T=100;p.protected=10^.3;p.G_R=10^5;p.B_u=2e8;p.lambda_c=0.025;
        if ~strcmp(model,'wide')
            angles=(0:u-1)'*(2*pi/u);
            radius=10*(u>1);
            data.pos_user(17-u:16,:)=[8000+radius*cos(angles),radius*sin(angles),-5*ones(u,1)];
        end
        % Each moving centre corresponds to 200 by 20 L elements.
        for a=1:5
            for b=1:5
                off=(a-3)*2*cos(pi/4);
                data.pos_unit((a-1)*5+b,:)=data.pos_RIS(:).'+[off .2*L*(b-3) off];
            end
        end
        beta=10^(db/10);
        g=4*pi*(.4*L)/p.lambda_c^2;
        amplitude=g*p.lambda_c/(4*pi*400);
    end
end
input=struct('U',u,'M',m,'layout',layout,'ratio',beta,'amplitude',amplitude,...
    'watts',p.P_T,'threshold',p.protected);
pos=[data.pos_user; data.pos_unit];
ray=complex(zeros(16+m,16)); atten=real(ray);
for i=1:16
    v=pos-data.pos_array(i,:);
    d=sqrt(sum(v.^2,2));
    alpha=acos(max(-1,min(1,(v*data.bore_sight(:))./d)));
    z=pi*p.D/p.lambda_c*sin(alpha);
    beam=besselj(1,z)./(2*z)+36*besselj(3,z)./z.^3;
    atten(:,i)=beam.*(p.lambda_c./(4*pi*d))*sqrt(p.G_R/(p.k_b*p.B_u*p.T_cs));
    ray(:,i)=exp((-2i*pi/p.lambda_c)*d);
end
surface=complex(zeros(u,m));
for j=1:u
    v=data.pos_unit-data.pos_user(16-u+j,:);
    surface(j,:)=exp((-2i*pi/p.lambda_c)*sqrt(sum(v.^2,2))).';
end
I=1+ids;
h=draws(16,16,1,I); g=draws(25,16,2,I); b=draws(6,25,3,I);
H=atten(1:16,:).*(sqrt(beta/(1+beta))*ray(1:16,:)+h./sqrt(1+beta));
G=atten(17:end,:).*(sqrt(beta/(1+beta))*ray(17:end,:)+g(1:m,:,:)./sqrt(1+beta));
B=amplitude*(surface+b(1:u,1:m,:))./sqrt(2);
s=RandStream('mt19937ar','Seed',3309957+400);
theta=rand(s,25,1000);
t=2*pi*theta(1:m,I);
if nargout==6
    law.mean=sqrt(beta/(1+beta))*ray.*atten;
    law.variance=atten.^2/(1+beta);
    law.ground=amplitude/sqrt(2)*surface;
    law.diffuse=amplitude^2/2;
end
end

function x=draws(r,c,index,I)
s=RandStream('mt19937ar','Seed',3309957+index*100);
u=rand(s,r,c,1000);v=rand(s,r,c,1000);
x=sqrt(-log(u(:,:,I))).*exp(2i*pi*v(:,:,I));
end

function val=getrow(x,index)
if iscell(x),val=x{index};else,val=x(index);end
end
