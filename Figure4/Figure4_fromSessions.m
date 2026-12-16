function results=Figure4_fromSessions(basepath,outdir,varargin)
% Generate panels B, C, D and E from the processed session files.
% D is the signed ON/OFF projection relative to no-opto C. Pass panelD to
% use an existing native axes or FIG file for D.
%
% r=Figure4_fromSessions(dataRoot,[],'circularStatsPath',circStatPath);
%
% BOptions, COptions, DOptions and EOptions accept panel-specific name/value
% pairs. With default C/D settings, the panels share one geometry fit.
% E requires CircStat.

if nargin<1, basepath=[]; end
basepath=figure4_data_root(basepath);
if nargin<2 || isempty(outdir), outdir=fullfile(fileparts(mfilename('fullpath')),'Figure4_results'); end
p=inputParser;
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'circularStatsPath','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
addParameter(p,'BOptions',{},@iscell);
addParameter(p,'COptions',{},@iscell);
addParameter(p,'DOptions',{},@iscell);
addParameter(p,'EOptions',{},@iscell);
addParameter(p,'panelD',[]);
addParameter(p,'statisticsSources',struct(),@(x)isstruct(x)&&isscalar(x));
addParameter(p,'saveFig',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'printStats',true,@(x)islogical(x)&&isscalar(x));
parse(p,varargin{:});
prm=p.Results;

before=findall(groot,'Type','figure');
try
    [sources.B,results.B]=figure4B(basepath,prm.BOptions{:},'visible','off','printStats',false);
    shareGeometry=isempty(prm.panelD) && isempty(prm.COptions) && isempty(prm.DOptions);
    if shareGeometry
        [sources.C,results.C]=figure4C(basepath,'collectOnManifold',true,'visible','off');
    else
        [sources.C,results.C]=figure4C(basepath,prm.COptions{:},'visible','off');
    end
    if isempty(prm.panelD)
        if shareGeometry
            [sources.D,results.D]=figure4D(results.C,'visible','off');
        else
            [sources.D,results.D]=figure4D(basepath,prm.DOptions{:},'visible','off');
        end
    else
        sources.D=prm.panelD;
    end
    [sources.E,results.E]=figure4E(basepath,'circularStatsPath',prm.circularStatsPath, ...
        prm.EOptions{:},'visible','off');
    [results.fig,results.axes,results.statistics]=plot_Figure4(sources, ...
        'visible',prm.visible,'outdir',outdir,'saveFig',prm.saveFig, ...
        'printStats',prm.printStats,'statisticsSources',prm.statisticsSources);
catch ME
    after=findall(groot,'Type','figure');
    close(after(~ismember(after,before)));
    rethrow(ME);
end
sourceFigures=[ancestor(sources.B,'figure') ancestor(sources.C,'figure') ancestor(sources.E,'figure')];
if isempty(prm.panelD), sourceFigures(end+1)=ancestor(sources.D,'figure'); end
close(sourceFigures);
end
