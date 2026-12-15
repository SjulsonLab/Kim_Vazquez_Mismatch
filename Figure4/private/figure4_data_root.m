function basepath=figure4_data_root(basepath)
if isempty(basepath)
    panelFolder=fileparts(fileparts(mfilename('fullpath')));
    basepath=fullfile(fileparts(panelFolder),'data');
end
if ~isfolder(basepath)
    error('Fig4:DataDirectory','Cannot find the processed session data directory %s.',basepath);
end
end
