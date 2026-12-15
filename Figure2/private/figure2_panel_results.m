function r=figure2_panel_results(source,varargin)
if isempty(source)
    folder=fileparts(fileparts(mfilename('fullpath')));
    source=fullfile(fileparts(folder),'data');
end
if isstruct(source) && isscalar(source)
    if ~isempty(varargin)
        error('Fig2:PanelSource','Analysis options require a session data directory.');
    end
    r=source;
    return;
end
if ~((ischar(source) && isrow(source)) || (isstring(source) && isscalar(source)))
    error('Fig2:PanelSource','Pass the session data directory or a Figure 2 results struct.');
end
if ~isfolder(source)
    error('Fig2:PanelSource','Cannot find the session data directory %s.',source);
end
% Run all analyses in their original order to preserve the seeded trial draws.
r=Figure2_fromSessions(source,[],varargin{:},'makeFig',false,'saveFig',false,'saveResults',false);
end
