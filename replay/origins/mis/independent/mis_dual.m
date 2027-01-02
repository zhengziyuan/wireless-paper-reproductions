function [y,w,gap,it,lo,reason]=mis_dual(B,a,tau,w,budget,accuracy)
%MIS_DUAL Minimize a convex sum of absolute values over a short simplex.
% Each complex coefficient is tau + sum_i w_i B_ij. Only a user-space
% Newton system is required, even when both apertures contain many cells.
d=numel(a);
I=eye(d);
reason=1;
for it=1:budget
    c=tau+w.'*B;
    modc=abs(c);
    y=exp(-1i*angle(c));
    grad=a+real(B*(y.'-1));
    % The line search below uses an exact difference of support values.
    [lo,j]=min(grad);
    gap=w.'*grad-lo;
    lo=lo+tau*sum(real(y)-1);
    if gap<=accuracy
        reason=0;
        break
    end
    if it==budget,break,end
    % One new violating vertex joins the support. A blocking constraint
    % truncates the Newton step exactly at the simplex boundary.
    use=find(w>0);
    add=w(j)==0;
    if add,use(end+1)=j;end %#ok<AGROW>
    l=numel(use);
    H=imag(B(use,:).*y)./sqrt(max(1e-9,modc));
    H=H*H.';
    R=ones(l+1);
    R(1:l,1:l)=H+1e-10*max(1,max(diag(H)))*eye(l);
    R(end,end)=0;
    centered=grad-grad(use(1));
    temp=R\[-centered(use);0];
    v=zeros(d,1);
    v(use)=temp(1:l);
    slope=centered.'*v;
    if (add && v(j)<=0) || slope>=0
        v=I(:,j)-w;
        slope=-gap;
    end
    blocked=v<0;
    t=min([1;-w(blocked)./v(blocked)]);
    if t<=0
        reason=2;
        break
    end
    b=v.'*B;
    for bt=1:24
        % |c+t*b|-|c|-t*Re(b*y) is the remainder after the linear
        % prediction. Rotate first and evaluate the remainder without
        % subtracting nearly equal large values.
        u=modc+t*(b.*y);
        pos=real(u)>0;
        delta=abs(u)-real(u);
        delta(pos)=imag(u(pos)).^2./(abs(u(pos))+real(u(pos)));
        if sum(delta)<=-.9999*t*slope,break,end
        t=.5*t;
    end
    if bt==24
        reason=3;
        break
    end
    w=max(0,w+t*v);
    w(w<1e-13)=0;
    w=w/sum(w);
end
y=y.';
end
