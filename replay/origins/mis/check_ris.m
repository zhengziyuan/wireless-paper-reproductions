function out=check_ris(folder)
%CHECK_RIS Rebuild the four comparison curves at two incidence angles.
if nargin==0,folder=fileparts(mfilename('fullpath'));end
files={'ris-normal.json','ris-records.json','pulse-normal.json','pulse-records.json'};
ref=[(.04*.0016)^2/.001,10^(-7.388)];
items=0; limits=0; allScores=cell(4,12); worst=zeros(1,4); unproved=0;
[c,r]=ndgrid(0:9,0:9);
for i=1:4
    input=jsondecode(fileread(fullfile(folder,files{i})));
    assert(numel(input)==12)
    for j=1:numel(input)
        t=input(j); assert(t.incidence==mod(i-1,2))
        if t.figure==15
            dbm=15+3*t.point;
            az=[0;90;0;90]; el=[30;30;70;70];
        else
            assert(t.figure==16)
            dbm=30; el=50;
            az=linspace(0,90,1+t.point)';
            if t.point==0,az=45;end
        end
        p=ref(ceil(i/2))*10^((dbm-30)/10);
        A=exp((2i*pi/3)*((sind(el).*cosd(az)+t.incidence)*r(:)'+...
            (sind(el).*sind(az))*c(:)'));
        k=size(A,1);
        results=nan(k,3);
        for n=1:numel(t.values)
            q=t.values(n); u=q.target+1;
            v=make_complex(q.phase); w=make_complex(q.weights);
            errors=zeros(1,4);
            bits=q.bits;
            assert(numel(v)==100 && numel(w)==k-1 && any(bits==[0 1 2]))
            assert(isnan(results(u,bits+1)))
            errors(1)=max(abs(abs(v)-1));
            if bits
                errors(2)=max(abs(v.^(2^bits)-1));
                if ~q.no_improving_pair,unproved=unproved+1;end
            end
            C=A([u,setdiff(1:k,u)],:);
            f=p*abs(C*v).^4;
            actual=f(1)/(1+sum(f(2:end)));
            g=C(1,:)-w.'*C(2:end,:);
            if bits==0
                support=norm(g,1);
            else
                % Sweep each event in increasing order in one alphabet sector.
                a=2*pi/2^bits;
                aligned=g.*exp(-1i*a*floor(angle(g)/a+.5));
                [~,event]=sort(angle(aligned));
                candidates=sum(aligned)+[0,cumsum((exp(1i*a)-1)*aligned(event))];
                support=max(abs(candidates));
                limits=limits+numel(candidates);
            end
            high=p*norm([support+1e-8;abs(w)/p^.25],4/3)^4;
            errors(3)=abs(actual-q.sinr)/(1+abs(q.sinr));
            errors(4)=abs(high-q.upper)/(1+q.upper);
            assert(max(errors)<1e-8 && actual<=high+1e-7)
            worst=max(worst,errors);
            results(u,bits+1)=actual;
            items=items+1;
        end
        assert(all(isfinite(results),'all') && min(results,[],'all')>0)
        allScores{i,j}=10*log10(min(results,[],1));
    end
end
gap=zeros(2,3);
for i=[1,3],gap(ceil(i/2),:)=max(abs(vertcat(allScores{i,:})-vertcat(allScores{i+1,:})),[],1);end
assert(max(gap(:,1))<1e-7 && items==540)
out=struct('designs',items,'supports',limits,'worst',worst,...
    'incidence_db',gap,'swap_caps',unproved);
end

function z=make_complex(a)
a=reshape(a,[],2);
z=complex(a(:,1),a(:,2));
end
