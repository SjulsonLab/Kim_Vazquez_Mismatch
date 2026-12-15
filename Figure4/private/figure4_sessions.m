function sessions=figure4_sessions(basepath)
experiment=dir(fullfile(basepath,'05*'));
experiment=experiment([experiment.isdir]);
if numel(experiment)~=1
    error('Fig4:Experiment','Expected one 05* control experiment under %s.',basepath);
end
sessions=dir(fullfile(experiment.folder,experiment.name,'*day*'));
sessions=sessions([sessions.isdir]);
end
