function [ax,results]=figure4C(basepath,varargin)
% Plot the no-opto/opto positions along the off-manifold novelty axis (C).
% [ax,r] = figure4C(dataRoot) reads and fits the processed session files.
% The source uses in-sample no-opto D-S axes. Pass nRepeats, nNull or visible
% as name/value options. Defaults use 100 repeats and 100,000 sign flips.

if nargin<1, basepath=[]; end
basepath=figure4_data_root(basepath);
repo=fileparts(mfilename('fullpath'));
oldPath=path; restorePath=onCleanup(@()path(oldPath));
oldRng=rng; restoreRng=onCleanup(@()rng(oldRng));
addpath(fullfile(repo,'helpers'));

before=findall(groot,'Type','figure');
try
    results=figure4_context_geometry(basepath,fullfile(repo,'Figure4_results'), ...
        varargin{:},'saveFig',false);
catch ME
    after=findall(groot,'Type','figure');
    close(after(~ismember(after,before)));
    rethrow(ME);
end
sourceFigures=[results.offmanifold.fig results.offmanifold.fig_closeToOpposite];
closeSources=onCleanup(@()close(sourceFigures(isgraphics(sourceFigures))));
source=findall(results.offmanifold.fig_closeToOpposite,'Type','axes','Tag','Fig4_source_C');
if numel(source)~=1, error('Fig4:PanelC','Expected one native off-manifold source axes.'); end
fig=figure('Color','w','Units','pixels','Position',[100 100 500 350], ...
    'Visible',results.parameters.visible,'Tag','Figure4C');
ax=copyobj(source,fig);
set(ax,'Units','normalized','PositionConstraint','innerposition','Position',[.18 .22 .77 .63]);
results.statisticsReport=ax.UserData.statisticsReport;
results.offmanifold=rmfield(results.offmanifold,{'fig','fig_closeToOpposite'});
end
