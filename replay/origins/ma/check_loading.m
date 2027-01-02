function out=check_loading(root)
%CHECK_LOADING Re-evaluate the four MRT policies from physical channel fields.
% No toolbox, numerical optimization or source workspace is required.
if nargin==0, root=fileparts(mfilename('fullpath')); end
geo=load_packet(root,'inputs/geometry');
a=load_packet(root,'inputs/fields-00');
b=load_packet(root,'inputs/fields-25');
z=cat(1,complex(a.real,a.imag),complex(b.real,b.imag));
assert(isequal(size(z),[50 10 8 7]))
initial=load_packet(root,'second_stage');
contact=load_packet(root,'contacts');
extra=load_packet(root,'loading-repairs');
updates=0; cases=0; trials=0; failures=0;
largest=zeros(1,6);
for k=[100 6]
    for n=[6 8]
        for m=1:n-1
            if n==6 && m==5
                name=sprintf('p-%d-30',k);
            else
                name=sprintf('m-%d-%d-%d',n,k,m);
            end
            layout=load_packet(root,['refined/' name]);
            q=load_packet(root,['loading/' name]);
            assert(strcmp(q.key,name) && layout.setup.n==n && layout.setup.m==m)
            fixed=zeros(n,2);
            for j=1:n
                fixed(j,:)=.5*[mod(j-1,n/2)-(n/2-1)/2 floor((j-1)/(n/2))-.5];
            end
            positions=layout.MRT.positions;
            for block={initial.rows,contact.rows}
                for j=1:numel(block{1})
                    v=item(block{1},j);
                    if v.certified && strcmp(v.key,name) && strcmp(v.mode,'MRT')
                        positions(v.layout+1,:,:)=reshape(v.variable,1,n,2);
                    end
                end
            end
            for side={'fixed','mobile'}
                states=q.(side{1});
                assert(numel(states.selected)==500 && all(ismember(states.selected,[0 1])))
                for g=1:50
                    u=reshape(geo.folded(g,1:m,:),m,2);
                    gain=reshape(geo.gain(g,1:m),1,m);
                    if strcmp(side{1},'mobile')
                        t=reshape(positions(g,:,:),n,2);
                    else
                        t=fixed;
                    end
                    centre=exp(2i*pi*t*u.').*sqrt(k*gain);
                    seen=zeros(10,1);
                    for s=1:10
                        h=(centre+reshape(z(g,s,1:n,1:m),n,m))/sqrt(k+1);
                        id=(g-1)*10+s;
                        first=states.amplitude(id,:);
                        more=states.support(id,:);
                        [va,~,vpa]=mrt(h,first);
                        [vb,~,vpb]=mrt(h,more);
                        if states.selected(id),p=more;else,p=first;end
                        [v,gap,power]=mrt(h,p);
                        seen(s)=v;
                        largest(1)=max(largest(1),abs(max(va,vb)-v));
                        largest(2)=max([largest(2),vpa-1,vpb-1,power-1]);
                        for j=1:numel(extra)
                            one=item(extra,j);
                            if strcmp(one.key,name) && strcmp(one.location,side{1}) && id==one.slot+1
                                assert(gap>1e-5)
                                largest(3)=max([largest(3),abs(v-one.old),abs(gap-one.initial_gap)]);
                                [v,gap,power]=mrt(h,one.power);
                                largest(4)=max([largest(4),abs(v-one.new),abs(gap-one.gap),power-1]);
                                assert(v>=seen(s)-1e-8)
                                updates=updates+1;
                            end
                        end
                        largest(5)=max(largest(5),gap);
                        failures=failures+double(gap>1e-5);
                        trials=trials+1;
                    end
                    largest(6)=max(largest(6),abs(mean(seen)-states.mean(g)));
                end
            end
            cases=cases+1;
        end
    end
end
assert(cases==24 && trials==24000 && updates==numel(extra) && failures==0)
assert(max(largest([1 2 3 4 6]))<1e-7)
out=struct('cases',cases,'trials',trials,'repairs',updates,'missed',failures,'bounds',largest);
end

function r=load_packet(root,file)
r=jsondecode(fileread(fullfile(root,[file '.json'])));
end

function r=item(data,i)
if iscell(data),r=data{i};else,r=data(i);end
end

function [value,gap,spent]=mrt(h,p)
p=p(:);
assert(all(p>=0) && sum(p)<=1+1e-9)
d=h./sqrt(sum(abs(h).^2));
beam=d.*sqrt(p.');
spent=norm(beam,'fro')^2;
fields=abs(h'*beam).^2;
g=abs(h'*d).^2;
noise=ones(numel(p),1);
for k=1:numel(p)
    noise(k)=noise(k)+sum(fields(k,[1:k-1 k+1:numel(p)]));
end
total=noise+diag(fields);
value=sum(log2(total./noise));
interference=g-diag(diag(g));
derivative=sum(g./total-interference./noise,1)/log(2);
gap=max(derivative)-derivative*p;
end
