function summary=range_limits(file)
% Check the fixed-orientation bounds using supplied path draws and PSD witnesses.
d=load(file);
assert(numel(d.limits)==8 && numel(d.families)==12);
w=zeros(8,4); rate=0; count=0; zeros_count=0;
for j=1:8
    entry=d.limits{j};
    w(j,:)=primal_dual(entry);
    assert(abs(w(j,1)-entry.lower)<1e-10 && abs(w(j,2)-entry.upper)<1e-10);
end
for j=1:12
    entry=d.families{j};
    for g=1:100
        [h,mask]=direct_path(entry,g);
        assert(isequal(mask,entry.activation(g,:)));
        zeros_count=zeros_count+mask(3);
        gain=sum(abs(h).^2,1)/0.001;
        gain=gain(gain>0);
        for k=1:numel(entry.powers)
            p=entry.powers(k)+1e-7;
            v=0;
            if ~isempty(gain)
                a=1./gain;
                lo=min(a); hi=lo+p;
                for r=1:100
                    level=(lo+hi)/2;
                    if sum(max(level-a,0))>p, hi=level; else, lo=level; end
                end
                x=max((lo+hi)/2-a,0);
                assert(abs(sum(x)-p)<1e-9);
                v=sum(log2(1+gain.*x));
            end
            rate=max(rate,abs(v-entry.rates(g,k)));
            count=count+1;
        end
    end
end
assert(rate<1e-9 && count==2000);
summary=struct('intervals',w,'max_rate_error',rate,'grid_count',numel(d.families), ...
    'rate_count',count,'direct_user_zeros',zeros_count);
end

function [h,mask]=direct_path(t,g)
k=t.users; b=t.b;
pos=locations(t.rows,t.cols);
h=complex(zeros(size(pos,1),k)); shadowed=0;
for u=1:k
    active=0;
    for p=1:2
        dir=reshape(t.bu(g,u,p,:),3,1);
        assert(abs(norm(dir)-1)<1e-13);
        if dir(3)<=0, continue, end
        active=active+1;
        amp=sqrt(2*(1+b)*dir(3)^b);
        h(:,u)=h(:,u)+t.bu_gain(g,u,p)*amp*exp(2i*pi*(pos*dir(1:2)));
    end
    shadowed=shadowed+(active==0);
end
a=t.br(g,:,3)>0; v=t.rb(g,:,3)>0;
mask=[~any(a),~any(a & v),shadowed];
end

function x=locations(r,c)
[i,j]=ind2sub([r,c],1:r*c);
x=[i(:)-(r+1)/2,j(:)-(c+1)/2]/2;
end

function out=primal_dual(t)
x=locations(t.rows,t.cols);
b=t.exponent;
Q=complex(t.primal_real,t.primal_imag);
y=t.dual(:);
assert(norm(Q-Q','fro')<1e-10 && numel(y)==66);
target=zeros(66,1); v=target;
D=zeros(size(Q)); n=0;
for a=-180:36:180
    for e=-45:18:45
        n=n+1;
        target(n)=(a>=18 && a<=36 && e>=18 && e<=36) || ...
            (a>=126 && a<=144 && e>=0 && e<=18);
        if e>0
            h=sqrt(2*(b+1)*sind(e)^b)*exp(2i*pi*cosd(e)*x*[cosd(a);sind(a)]);
            v(n)=real(h'*Q*h);
            D=D+y(n)*(h*h');
        end
    end
end
z=norm(target)^2;
low=(2*y'*target-y'*y)/z;
high=norm(v-target)^2/z;
e1=min(eig((Q+Q')/2)); e2=min(eig(-(D+D')/2));
assert(sum(target)==2 && e1>0 && e2>1e-13);
assert(low>0 && high>=low && high-low<1e-6 && high<1);
out=[low,high,e1,e2];
end
