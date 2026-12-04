function [list,root] = GetRunList(experiment)
filelisting = dir([experiment,'_Run*']);
filenames = struct2cell(filelisting);
list = filenames(1,:);
root = filenames{2,1};
fprintf("Found %d runs for %s",length(list),experiment);
end