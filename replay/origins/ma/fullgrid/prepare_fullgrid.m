function result = prepare_fullgrid(destination,nt,dv)
%PREPARE_FULLGRID Freeze MATLAB statistical operands for a paired search.
% For all 26 grids use prepare_fullgrid('operands').
% For one grid use prepare_fullgrid('example',4,18).
if nargin<2,nt=[4 6];end
if nargin<3,dv=[];end
assert(isempty(dv)||isscalar(nt))
if ~isfolder(destination),mkdir(destination);end
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
geometry=jsondecode(fileread(fullfile(root,'inputs','geometry.json')));
assert(isequal(size(geometry.folded),[100 7 2]))
files={};
for n=nt
    assert(ismember(n,[4 6]))
    m=n-1;
    if isempty(dv),points=3:18-3*(n-4);else,points=dv;end
    for d=points
        file=fullfile(destination,sprintf('operand-%d-%02d.mat',n,d));
        assert(~isfile(file),'Use a fresh output folder')
        gains=zeros(50,m);
        fields=complex(zeros(d*d,n*m/2,50));
        for i=0:49
            p=grid_fields(geometry,n,d,i);
            if i==0
                grid=p.grid;
                factor=p.factor;
            end
            assert(isequal(p.grid,grid) && p.factor==factor)
            gains(i+1,:)=p.beta;
            fields(:,:,i+1)=[p.waves,p.diffs];
        end
        assert(max(abs(abs(fields)-1),[],'all')<1e-13)
        save(file,'grid','factor','gains','fields','-v6')
        stream=fopen(file,'rb');
        cleaner=onCleanup(@()fclose(stream));
        data=fread(stream,Inf,'*uint8');
        clear cleaner
        md=java.security.MessageDigest.getInstance('SHA-256');
        md.update(typecast(data,'int8'));
        digest=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
        files{end+1}=struct('n',n,'d',d,'bytes',numel(data),'digest',digest); %#ok<AGROW>
    end
end
result=struct('layouts',50,'grids',numel(files),'files',{files});
end
