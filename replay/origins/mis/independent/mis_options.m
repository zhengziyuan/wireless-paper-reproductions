function opt=mis_options()
%MIS_OPTIONS Geometry-independent budget for the communication comparison.
opt=struct('starts',6000,'rounds',24,'block',64,'top',8,...
    'outer',240,'inner',48,'corrector',5,'seed_offset',0);
end
