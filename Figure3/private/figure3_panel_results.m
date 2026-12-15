function r=figure3_panel_results(source,varargin)
if isempty(source)
    folder=fileparts(fileparts(mfilename('fullpath')));
    source=fullfile(fileparts(folder),'data');
end
if isstruct(source) && isscalar(source)
    if ~isempty(varargin)
        error('Fig3:PanelSource','Analysis options require a session data directory.');
    end
    r=source;
    return;
end
if ~((ischar(source) && isrow(source)) || (isstring(source) && isscalar(source)))
    error('Fig3:PanelSource','Pass the session data directory or a Figure 3 results struct.');
end
if ~isfolder(source)
    error('Fig3:PanelSource','Cannot find the session data directory %s.',source);
end
r=Figure3_fromSessions(source,[],varargin{:},'makeFig',false,'saveFig',false,'saveResults',false);
end
