function out=check_power
%CHECK_POWER Verify the forward sweep with the independent matrix implementation.
folder=fullfile(fileparts(mfilename('fullpath')),'power');
out=check_echo(folder);
assert(out.states==300)
end
