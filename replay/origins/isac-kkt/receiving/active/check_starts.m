function out=check_starts(first,stop,folder)
%CHECK_STARTS Re-evaluate all three paired and the physical-only experiments.
%   check_starts() checks every stored axis root, old-feasible neighbor,
%   selected initialization and joint solution, including rejected endpoints.
if nargin<1 || isempty(first), first=0; end
if nargin<2 || isempty(stop), stop=390; end
if nargin<3 || isempty(folder), folder=fileparts(mfilename('fullpath')); end
out=check_active(first,stop,folder,true);
end
