function report=independent_echo(records)
% Ordered event sweep in one phase cell. Verify feasible values and dual bounds.
assert(numel(records)==72)
M=10;
a=[0 90 0 90];e=[30 30 70 70];x=(0:M-1)';
S=zeros(4,M*M);
for k=1:4
    v=exp(2i*pi/3*x*(sind(e(k))*[cosd(a(k)),sind(a(k))]));
    S(k,:)=kron(v(:,1),v(:,2)).';
end
report=zeros(72,7);
for j=1:numel(records)
    u=records(j);k=u.target+1;
    cols=[k setdiff(1:4,k)];
    c=S(cols,:);
    v=complex(u.phase(:,1),u.phase(:,2));
    weight=complex(u.weights(:,1),u.weights(:,2));
    assert(max(abs(abs(v)-1))<1e-12)
    if u.bits
        assert(max(abs(v.^(2^u.bits)-1))<1e-10)
    end
    p=10^((u.dbm-30)/10)*10^(-73.88/10);
    y=c*v;
    gain=p*abs(y).^4;
    value=gain(1)/(1+sum(gain(2:4)));
    coeff=c(1,:)-weight.'*c(2:4,:);
    if ~u.bits
        upper=norm(coeff,1);
    else
        h=2*pi/(2^u.bits);
        phased=coeff.*exp(-1i*h*floor(angle(coeff)/h+.5));
        hit=angle(phased)+h/2;
        [~,order]=sort(hit);
        % At each breakpoint a single phasor advances by one step.
        trial=sum(phased)+[0 cumsum((exp(1i*h)-1)*phased(order))];
        upper=max(abs(trial));
    end
    bound=p*norm([upper+1e-8;abs(weight)*p^(-1/4)],4/3)^4;
    err=max(abs(y-complex(u.fields(:,1),u.fields(:,2))));
    assert(abs(value-u.value)<1.e-10 && err<1.e-9)
    assert(abs(bound-u.limit)<1.e-10 && value<=bound)
    gap=10*log10(bound/value);
    report(j,:)=[u.dbm u.target u.bits err abs(value-u.value) abs(bound-u.limit) gap];
end
end
