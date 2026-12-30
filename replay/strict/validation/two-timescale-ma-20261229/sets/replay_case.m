function result=replay_case(packet)
% Verify identical finite inputs before applying a shortlist.
if ischar(packet)||isstring(packet),packet=jsondecode(fileread(packet));end
[~,hex]=grid_model(packet.job);
d=java.security.MessageDigest.getInstance('SHA-256');
d.update(uint8(hex2dec(reshape(hex,2,[])')));
identity=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
assert(strcmp(identity,packet.digest),'Different operands. Regenerate the shortlist with --wire.')
result=finish_grid(packet.job,packet.short);
for mode={'MRT','ZF'}
    m=mode{1};want=packet.short.(m);got=result.(m);
    assert(isequal(got.indices(:),want.indices(:)) && got.ties==want.ties)
    assert(isequal(got.product(:),want.product(:)))
end
end
