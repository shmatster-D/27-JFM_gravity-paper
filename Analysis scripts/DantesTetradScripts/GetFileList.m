function list = GetFileList(folder,identifier)
filelisting = dir([folder,'/',identifier]);
filenames = struct2cell(filelisting);
list = filenames(1,:);
end