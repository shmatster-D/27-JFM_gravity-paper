function [ubetas,utaups] = GetBetasTaups(folder)
list = GetFileList(folder,'*.h5');
ubetas = unique(h5read([folder,'/',list{1}],'/beta'));
utaups = unique(h5read([folder,'/',list{1}],'/taup'));
utaups(utaups==0)=[];
end