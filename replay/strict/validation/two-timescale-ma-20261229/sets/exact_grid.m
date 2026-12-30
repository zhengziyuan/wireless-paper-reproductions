function [idx,ties,decimal]=exact_grid(P,sets,kind)
% Resolve the short list with Java arbitrary-precision integers. All
% products are compared as ratios by cross multiplication, without logs.
m=numel(P.beta);n=m+1;
assert(usejava('jvm') && ismember(m,[3,5]) && size(sets,2)==n && ~isempty(sets));
assert(isequal(sets,unique(sets,'rows')) && all(diff(sets,1,2)>0,'all'));
mrt=strcmp(kind,'MRT');
Z=integer(0);one=integer(1);S=one.shiftLeft(128);S2=S.multiply(S);S4=S2.multiply(S2);
b=cell(1,m);bs=Z;
for i=1:m
    b{i}=scaled(P.beta(i),S);bs=bs.add(b{i});
end
noise=scaled(1e-11,S);
if strcmp(kind,'MRT')
    waves=P.diffs; cols=m*(m-1)/2;
else
    assert(strcmp(kind,'ZF'));
    waves=P.waves; cols=m;
end
s=scaled(P.factor,S);
points=unique(sets(:));re=cell(size(waves));im=re;
for k=points'
    for j=1:cols
        x=scaled(real(waves(k,j)),S);y=scaled(imag(waves(k,j)),S);
        if ~mrt, x=x.multiply(s);y=y.multiply(s);end
        re{k,j}=x;im{k,j}=y;
    end
end
idx=[];best=Z;denom=one;ties=0;
for t=1:size(sets,1)
    chosen=sets(t,:);
    if mrt
        offset=bs.multiply(noise).multiply(integer(n*101^2)).multiply(S2);
        d=repmat({offset},1,m);
        j=0;
        for u=1:m-1
            for v=u+1:m
                j=j+1;x=Z;y=Z;
                for k=chosen
                    x=x.add(re{k,j});y=y.add(im{k,j});
                end
                power=x.multiply(x).add(y.multiply(y)).multiply(integer(100^2));
                factor=power.add(S2.multiply(integer(n*201)));
                term=factor.multiply(b{u}).multiply(b{v});
                d{u}=d{u}.add(term);d{v}=d{v}.add(term);
            end
        end
        top=one;bot=one;
        for i=1:m
            signal=b{i}.multiply(b{i}).multiply(integer(n*n*101^2+n*201)).multiply(S2);
            top=top.multiply(d{i}.add(signal));
            bot=bot.multiply(d{i});
        end
    else
        R=cell(m,m);I=R;
        for u=1:m
            for v=u:m
                r=Z;t2=Z;
                for k=chosen
                    x=re{k,u};y=im{k,u};a=re{k,v};c=im{k,v};
                    r=r.add(x.multiply(a)).add(y.multiply(c));
                    t2=t2.add(x.multiply(c)).subtract(y.multiply(a));
                end
                R{u,v}=integer(101).multiply(r);
                if u==v, R{u,v}=R{u,v}.add(S4.multiply(integer(n)));end
                I{u,v}=integer(101).multiply(t2);
            end
        end
        D=minor(R,I);top=one;bot=one;
        mult=integer(n*101*m).multiply(S4).multiply(noise);
        for i=1:m
            mask=(1:m)~=i;
            c=minor(R(mask,mask),I(mask,mask));
            line=mult.multiply(c);
            bot=bot.multiply(line);
            top=top.multiply(line.add(b{i}.multiply(D)));
        end
    end
    assert(bot.signum()>0 && top.compareTo(bot)>0);
    judge=top.multiply(denom).compareTo(bot.multiply(best));
    if judge>0
        best=top;denom=bot;idx=chosen;ties=1;
    elseif judge==0
        ties=ties+1;
    end
end
g=best.gcd(denom);
decimal={char(best.divide(g).toString()),char(denom.divide(g).toString())};
end

function d=minor(R,I)
n=size(R,1);p=integer(1);
for j=1:n-1
    q=R{j,j};assert(q.signum()>0 && I{j,j}.signum()==0);
    for k=j+1:n
        a=R{j,k};b=I{j,k};
        for r=k:n
            x=R{j,r};y=I{j,r};
            u=q.multiply(R{k,r}).subtract(a.multiply(x)).subtract(b.multiply(y));
            v=q.multiply(I{k,r}).subtract(a.multiply(y)).add(b.multiply(x));
            U=u.divideAndRemainder(p);V=v.divideAndRemainder(p);
            assert(U(2).signum()==0 && V(2).signum()==0);
            R{k,r}=U(1);I{k,r}=V(1);
        end
    end
    p=q;
end
d=R{n,n};assert(d.signum()>0 && I{n,n}.signum()==0);
end

function z=integer(n)
z=javaMethod('valueOf','java.math.BigInteger',int64(n));
end

function a=scaled(x,s)
v=javaObject('java.math.BigDecimal',double(x));
w=javaObject('java.math.BigDecimal',s);
a=v.multiply(w).toBigIntegerExact();
end
