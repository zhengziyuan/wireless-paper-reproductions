function info=check_channels(folder)
%CHECK_CHANNELS Independent sample generation, protected prices and beams.
if nargin<1,folder=fullfile(fileparts(mfilename('fullpath')),'channels');end
files=dir(fullfile(folder,'panel-*.json'));
assert(~isempty(files))
gap=zeros(1,9); total=0; draws=0; admitted=0;
for i=1:numel(files)
    q=jsondecode(fileread(fullfile(folder,files(i).name)));
    [H,G,B,t,setting]=channel_bank(q.panel,q.index);
    assert(setting.M==q.M && setting.U==q.users && setting.layout==q.layout && q.n==1000)
    u=q.users;k=16-u;
    [base,valid,control]=admit_channels(H,u);
    draws=draws+q.n;
    admitted=admitted+sum(valid);
    assert(isequal(reshape(find(~valid)-1,[],1),reshape(q.admission.excluded,[],1)))
    assert(sum(valid)==q.admission.admitted)
    gap(1)=max([gap(1),abs(control.minimum-q.admission.min_upper),abs(control.maximum-q.admission.max_upper)]);
    array=find(valid);
    fields={'Direct','Random','TwoStage','Alternating','Joint'};
    improved=fullfile(folder,strrep(files(i).name,'panel-','refined-'));
    if isfile(improved)
        x=jsondecode(fileread(improved));
        fields=[fields {'Trust','Polished'}];
        for j=6:7
            q.methods.(fields{j})=x.methods.(fields{j});
            q.raw.(fields{j})=x.raw.(fields{j});
        end
    end
    for m=1:numel(fields)
        row=q.methods.(fields{m});
        for j=1:numel(row.samples)
            a=row.samples(j);
            col=1+a.draw;
            assert(valid(col))
            W=a.W.real+1i*a.W.imag;
            p=a.angles(:);
            X=H(:,:,col);
            if m==2,gap(2)=max(gap(2),max(abs(p-t(:,col))));end
            if m>1,X(k+1:end,:)=X(k+1:end,:)+B(:,:,col)*diag(exp(1i*p))*G(:,:,col);end
            S=abs(X*W).^2;
            ratio=diag(S)./(1+sum(S.*(1-eye(16)),2));
            rate=log2(1+ratio(k+1:end));
            gap(3)=max(gap(3),abs(norm(W,'fro')^2-25));
            gap(4)=max(gap(4),max(abs(ratio(1:k)-2)));
            gap(5)=max([gap(5),abs(sum(rate)-a.value),max(abs(rate-a.rates(:)))]);
            assert(abs(q.raw.(fields{m})(array==col)-a.value)<1e-7)
            % Recover prices independently from a protected-only start.
            y=price_channels(H(:,:,col),G(:,:,col),B(:,:,col),p,a.weights(:),base(:,col),[],m>1);
            gap(6)=max(gap(6),max(abs(y.power-a.prices(:))));
            gap(7)=max(gap(7),abs(y.rate-a.value));
            z=backmap(H(:,:,col),G(:,:,col),B(:,:,col),p,y.power,m>1);
            gap(8)=max(gap(8),max(abs(z.rates-rate)));
            gap(9)=max(gap(9),abs((max(y.gs)-a.weights(:)'*y.gs)-a.gap));
            total=total+1;
        end
    end
end
assert(all(isfinite(gap)) && max(gap)<1e-5)
info=struct('groups',numel(files),'channels',draws,'admitted',admitted,'beams',total,'max_errors',gap);
end
