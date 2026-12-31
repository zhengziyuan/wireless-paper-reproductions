function report=check_study()
% Public one-call verification of both main and alternative SST arrays.
% The check does not require generated MAT files or optimization toolboxes.
root=fileparts(mfilename('fullpath'));
report.main=check_six();
items=dir(fullfile(root,'aperture','batch-*.json'));
files=cellfun(@fullfile,{items.folder},{items.name},'UniformOutput',false);
report.aperture=check_six('',files);
assert(report.main.points==314 && report.main.methods==3724)
assert(report.aperture.points==96 && report.aperture.methods==192)
report.orientation=axes_check();
end

function r=axes_check()
% The first coordinate increments the row. The second increments the column.
% Derive both steps afresh for a non-boresight user on each SST geometry.
row_error=0;
col_error=0;
count=0;
for signed=[false true]
    for latitude=[1.25 2.5]
        for rows=[6 4]
            cols=48/rows;
            cfg=struct('signed',signed,'single',latitude,'cells',25);
            if rows==4
                cfg.antenna_rows=4;
            end
            x=six_links(cfg);
            sat=6928000*[cosd(latitude)*cosd(100);cosd(latitude)*sind(100);sind(latitude)];
            u=6378000*[cosd(-2)*cosd(102);cosd(-2)*sind(102);sind(-2)];
            normal=-sat/norm(sat);
            a=(eye(3)-normal*normal.')*[1;0;0];
            a=a/norm(a);
            b=cross(normal,a);
            ray=(u-sat)/norm(u-sat);
            dc=b.'*ray;
            if ~signed
                dc=abs(dc);
            end
            row_phase=exp(-2i*pi*0.25/0.025*(a.'*ray));
            col_phase=exp(-2i*pi*0.25/0.025*dc);
            D=reshape(x.d(1,1,:),cols,rows).';
            assert(max(abs(abs(D)-1),[],'all')<1e-12)
            dr=D(2:end,:)-row_phase*D(1:end-1,:);
            dc=D(:,2:end)-col_phase*D(:,1:end-1);
            row_error=max(row_error,max(abs(dr),[],'all'));
            col_error=max(col_error,max(abs(dc),[],'all'));
            count=count+1;
        end
    end
end
assert(row_error<1e-11 && col_error<1e-11 && count==8)
r=struct('cases',count,'row_error',row_error,'column_error',col_error);
end
