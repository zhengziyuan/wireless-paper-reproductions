function [a,B,id,J]=mis_tangent(g,z,id)
%MIS_TANGENT Phase contributions for a fixed per-user schedule.
if nargin<3
    [~,id]=mis_scan(g,z);
end
v=g.A.*z(1:g.M).';
if g.N>0
    loc=(1:g.L)'+g.L*(g.cells(:,id).'-1);
    v(loc)=v(loc).*z(g.M+1:end).';
    h=sum(v,2);
    v=[v,reshape(v(loc),g.L,g.N)];
else
    h=sum(v,2);
end
a=abs(h);
B=v.*exp(-1i*angle(h));
J=(-2*g.K/g.M^2)*a.*imag(B);
end
