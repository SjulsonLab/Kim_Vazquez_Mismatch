function [ax,r] = figure2B(source,layout,varargin)
% Plot the session-level angular shifts.
% figure2B(dataRoot) computes Figure 2 from processed session files.
% Pass the results struct to reuse the analysis for another panel.
% The panels share a seeded run to preserve the original trial draws.
% Use figure2B(dataRoot,[],'circularStatsPath',circStatPath) if CircStat is off the MATLAB path.
if nargin < 1, source=[]; end
r=figure2_panel_results(source,varargin{:});
if nargin < 2 || isempty(layout)
    fig=figure('Color','w','Units','pixels','Position',[40 40 640 515], ...
        'Visible',r.params.visible,'Tag','Figure2B');
    layout=struct('figure',fig,'axes',[0.14 0.28 0.80 0.60],'tests',[0.14 0.06 0.80 0.15]);
end
fig=layout.figure;
orange=[1 0.5 0]; blue=[0 0 1];
ax=axes(fig,'Position',layout.axes,'Tag','Fig2_B'); hold(ax,'on');
names={'C45','C135','S135','D45','S45','D135'};
labels={'C45','C135','S135','D45','S45','D135'};
cols=[orange;blue;blue;orange;orange;blue];
for j=1:6, dot_mean(ax,j,r.sessionSummary.B.(names{j}),cols(j,:)); end
yline(ax,0,'k--'); xlim(ax,[0.5 6.5]);
set(ax,'XTick',1:6,'XTickLabel',labels,'TickDir','out','FontSize',9,'Box','off');
ylabel(ax,'Decoded − presented orientation (deg)');
title(ax,{'B  Angular shifts';[unit_label(r.params.statisticalUnit,false) ', mean ± SEM']},'FontSize',10);
% Readable test labels outside the data area; no bracket stack obscures dots.
S=r.stats.B; ps=selected_p(S,r.params.pAdjustment);
textlines={sprintf('Paired t-tests; %s P:',adjustment_label(r.params.pAdjustment)), ...
    sprintf('C135–S135: %s   C45–D45: %s',ptext(ps(1)),ptext(ps(2))), ...
    sprintf('C45–S45: %s   C135–D135: %s',ptext(ps(3)),ptext(ps(4))), ...
    sprintf('S135–D45: %s   S45–D135: %s',ptext(ps(6)),ptext(ps(7)))};
annotation(fig,'textbox',layout.tests,'String',textlines, ...
    'EdgeColor','none','FontSize',8,'Interpreter','none','FitBoxToText','off');
end
