function out=check_multistart(layouts,deep,root)
%CHECK_MULTISTART Re-evaluate both new array choices and user bounds.
% By default cover all 100 user layouts at 11 factors. With deep=true,
% also recompute the rates for all 64 surrogate candidates at each point.
% Layout ids are zero based. Example: check_multistart(0,true).
if nargin<1,layouts=0:99;end
if nargin<2,deep=false;end
if nargin<3,root=[];end
out=check_average(layouts,deep,root,'multi');
end
