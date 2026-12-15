function [ax,results]=figure4D(source,varargin)
% Plot the eight signed ON/OFF projections relative to no-opto C (panel D).
% [ax,r] = figure4D(dataRoot) fits the processed session files.
% Also accepts the ON/OFF geometry result or the numeric output of
% fig4C_projections_relativeToNoOptoC (in memory or as a results MAT file).
% Each space uses its own no-opto S-D span, shared across opto states.
% sourceOptions accepts fitting options such as {'nRepeats',100}.

if nargin<1, source=[]; end
p=inputParser;
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'normalization','sdSpan',@(x)any(strcmp(x,{'sdSpan','none'})));
addParameter(p,'sourceOptions',{},@iscell);
parse(p,varargin{:});
prm=p.Results;
repo=fileparts(mfilename('fullpath'));
oldPath=path; restorePath=onCleanup(@()path(oldPath));
oldRng=rng; restoreRng=onCleanup(@()rng(oldRng));
addpath(fullfile(repo,'helpers'));

[on,off,sourceParameters]=projection_source(source,repo,prm.sourceOptions);
% Keep the source's related absolute-projection statistics in the report.
magnitude=noOptoC_onOff_magnitude_metrics(on,off,'normalization',prm.normalization);
signed=noOptoC_onOff_magnitude_metrics(on,off,'normalization',prm.normalization,'measure','signed');
magnitude.ranova=noOptoC_projection_rmanova(magnitude.caseData);
signed.ranova=noOptoC_projection_rmanova(signed.caseData);
signed.metadata.caseScope='Same common ON/OFF cases as the absolute-projection analysis';
signed.metadata.analysisRevision='original_Fig4C_signed_onOff_Cno_2026_12_09';

results.settings=prm;
results.sourceParameters=sourceParameters;
results.sourceOnSessions=on;
results.sourceSessions=off;
results.signed=signed;
results.relatedMagnitude=struct('statistics',magnitude.statistics,'ranova',magnitude.ranova);
[results.signedFigure,ax]=draw_signed_projection(signed,prm);
results.signedAxes=ax;
ax.UserData.statisticsReport=signed;
ax.UserData.statisticsReport.relatedMagnitude=results.relatedMagnitude;
end

function [on,off,prm]=projection_source(source,repo,options)
isText=(ischar(source) && isrow(source)) || (isstring(source) && isscalar(source));
if isempty(source) || (isText && isfolder(source))
    if mod(numel(options),2)~=0
        error('Fig4:PanelDOptions','sourceOptions must contain name/value pairs.');
    end
    names=lower(string(options(1:2:end)));
    if any(ismember(names,["savefig","visible","nnull","collectonmanifold"]))
        error('Fig4:PanelDOptions','sourceOptions may only override the fitting options.');
    end
    root=figure4_data_root(source);
    before=findall(groot,'Type','figure');
    closeSource=onCleanup(@()close_new(before));
    source=figure4_context_geometry(root,fullfile(repo,'Figure4_results'),options{:}, ...
        'saveFig',false,'visible','off','nNull',100,'collectOnManifold',true);
else
    if ~isempty(options)
        error('Fig4:PanelDOptions','Fitting options require a processed session data directory.');
    end
    if isText
        if ~isfile(source)
            error('Fig4:PanelDSource','Cannot find the data directory or projection MAT file %s.',source);
        end
        saved=load(source,'results');
        if ~isfield(saved,'results')
            error('Fig4:PanelDSource','The MAT file must contain a Figure 4 projection results struct.');
        end
        source=saved.results;
    end
end

prm=struct();
if isstruct(source) && isscalar(source) && all(isfield(source,{'onmanifold','offmanifold'})) && ...
        isfield(source.onmanifold,'session') && isfield(source.offmanifold,'session')
    on=source.onmanifold.session;
    off=source.offmanifold.session;
    if isfield(source,'parameters'), prm=source.parameters; end
elseif isstruct(source) && isscalar(source) && all(isfield(source,{'sourceOnSessions','sourceSessions'}))
    on=source.sourceOnSessions;
    off=source.sourceSessions;
    if isfield(source,'sourceParameters'), prm=source.sourceParameters; end
else
    error('Fig4:PanelDSource','Pass the data directory or results containing both ON and OFF source sessions.');
end
end

function close_new(before)
after=findall(groot,'Type','figure');
close(after(~ismember(after,before)));
end

function [fig,ax]=draw_signed_projection(results,prm)
A=results.caseData; P=results.pooled;
Y=[A.OnS,A.OnSOpto,A.OnD,A.OnDOpto,A.OffS,A.OffSOpto,A.OffD,A.OffDOpto];
x=[1 2.2 3.3 4.5 6 7.2 8.3 9.5];
stimuli={'standard','standard','deviant','deviant','standard','standard','deviant','deviant'};
axesNames={'ON S-D','ON S-D','ON S-D','ON S-D','OFF S-D','OFF S-D','OFF S-D','OFF S-D'};
% Keep70% of prior width and original350-pixel height. Manual text provides reliable
% three-line horizontal category labels in MATLAB R2021a.
fig=figure('Color','w','Visible',prm.visible,'Units','pixels', ...
    'Position',[100 100 350 350],'Tag','Figure4D');
ax=axes(fig,'Position',[.22 .21 .75 .76]); hold(ax,'on');
jitter=linspace(-.07,.07,height(A))'; colors=repmat([0 0 0;1 .5 0],numel(x)/2,1);
for k=1:height(A)
    for j=1:2:numel(x)
        plot(ax,x(j:j+1)+jitter(k),Y(k,j:j+1),'-','Color',[.8 .8 .8],'HandleVisibility','off');
    end
end
for j=1:numel(x)
    scatter(ax,x(j)+jitter,Y(:,j),40,colors(j,:),'o','filled', ...
        'MarkerFaceAlpha',.5,'MarkerEdgeAlpha',.5,'HandleVisibility','off','Tag','CnoProj_observations');
end
errorbar(ax,x,mean(Y,1),std(Y,0,1)/sqrt(height(A)),'ko', ...
    'MarkerFaceColor','w','MarkerEdgeColor','k','MarkerSize',8, ...
    'LineStyle','none','LineWidth',1.2,'CapSize',5,'HandleVisibility','off','Tag','CnoProj_meanSEM');
yline(ax,0,'k:','HandleVisibility','off');
set(ax,'XTick',x,'XTickLabel',[],'Box','off','TickDir','out','FontSize',9);
xlimits=[x(1)-.5 x(end)+.5]; xlim(ax,xlimits);
low=min([0;Y(:)]); high=max([0;Y(:)]); scale=high-low;
if scale<=eps, scale=1; end
for pair=1:numel(x)/2
    component="S"; if mod(pair,2)==0, component="D"; end
    space="On"; if pair>2, space="Off"; end
    row=P(P.Space==space&P.Component==component,:);
    j=2*pair-1; top=max(Y(:,j:j+1),[],'all')+.10*scale;
    plot(ax,[x(j) x(j) x(j+1) x(j+1)], ...
        [top-.025*scale top top top-.025*scale],'-k','LineWidth',1,'HandleVisibility','off');
    label=sprintf('P = %.3g',row.PValue);
    if ~isfinite(row.PValue), label='P undefined'; end
    text(ax,mean(x(j:j+1)),top+.025*scale,label,'HorizontalAlignment','center','FontSize',7,'Tag','CnoProj_PValue');
end
ylim(ax,[low-.05*scale high+.30*scale]);
categoryLabels=cell(numel(x),3); labelFont=6;
for j=1:numel(x)
    state='no-opto'; if mod(j,2)==0, state='opto'; end
    categoryLabels(j,:)={state,stimuli{j},axesNames{j}};
    text(ax,(x(j)-xlimits(1))/diff(xlimits),-.065,categoryLabels(j,:), ...
        'Units','normalized','HorizontalAlignment','center','VerticalAlignment','top', ...
        'FontSize',labelFont,'Interpreter','none','Clipping','off','Tag','CnoProj_XLabel');
end
description='Signed projection from no-opto C';
if strcmp(prm.normalization,'sdSpan'), ylabel(ax,{description,'/ no-opto S-D span'});
else, ylabel(ax,{description,'(source units)'}); end
% Title omitted to give the narrower figure more plotting room.
% Full statistical context remains in saved metadata/tables without a long
% caption overflowing the compact canvas. Means and SEM are unchanged.
ax.UserData=struct('CategoryLabels',{categoryLabels},'NPairs',height(A), ...
    'summary','Mean +/- SEM; raw two-sided paired t; 45/135 separate; dependence unmodeled; in-sample axes');
ax.Tag='Fig4_source_D_signedProjection';
ax.UserData.panel='4D';
ax.UserData.measure='signed';
end
