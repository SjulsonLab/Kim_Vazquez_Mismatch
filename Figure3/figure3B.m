function [ax,r] = figure3B(source,layout,varargin)
% Plot held-out standard/deviant decoding at fixed orientations.
% figure3B(dataRoot) computes the shared analysis from session files.
% Pass a results struct to reuse the same folds or call figure3B(dataRoot,[],Name,Value)
% to set analysis options from Figure3_fromSessions.
if nargin < 1, source=[]; end
r=figure3_panel_results(source,varargin{:});
[~,~,scores,pB]=figure3_summary(r);
nSess=size(scores,1);
if nargin < 2 || isempty(layout)
    fig=figure('Color','w','Units','pixels','Position',[60 60 760 540], ...
        'Visible',figure3_visibility(r),'Tag','Figure3B');
    layout=struct('figure',fig,'axes',[0.14 0.29 0.80 0.55],'note',[0.14 0.015 0.80 0.115]);
end
fig=layout.figure;
ax=axes(fig,'Position',layout.axes,'PositionConstraint','innerposition','Tag','Fig3_B');
hold(ax,'on');

spaceNames={'Full','On-manifold','Off-manifold'};
spaceColors=[.22 .22 .22;.28 .62 .30;.58 .24 .75];
for iOri=1:2
    xx=4*(iOri-1)+(1:3); values=100*scores(:,:,iOri);
    for iSess=1:nSess
        plot(ax,xx,values(iSess,:),'Color',[.78 .78 .78],'LineWidth',.75);
    end
    for iSpace=1:3
        c=spaceColors(iSpace,:); v=values(:,iSpace);
        scatter(ax,xx(iSpace)+jitter(nSess,.08),v,40, ...
            'MarkerFaceColor',c,'MarkerEdgeColor',c,'MarkerFaceAlpha',.65);
        [m,e]=mean_and_error(v);
        errorbar(ax,xx(iSpace),m,e,'ko','MarkerFaceColor','w', ...
            'LineWidth',1.35,'CapSize',9,'MarkerSize',8);
    end
end
yline(ax,50,'k--','LineWidth',1); xline(ax,4,'k:','LineWidth',.75);
set(ax,'XTick',[1 2 3 5 6 7],'XTickLabel',repmat(spaceNames,1,2), ...
    'TickDir','out','Box','off','FontSize',10);
xtickangle(ax,24); xlim(ax,[.55 7.45]);
finiteScores=100*scores(isfinite(scores));
if isempty(finiteScores), lower=48; else, lower=max(0,min(48,min(finiteScores)-3)); end
ylim(ax,[lower 100]);
ylabel(ax,{'Held-out S vs D';'balanced accuracy (%)'});
title(ax,{'B  Context decoding';'45° (left) and 135° (right)'},'FontSize',12);
% Keep P values outside the data region, including sessions at 100% accuracy.
annotation(fig,'textbox',layout.note,'String', ...
    {sprintf('One-sided session sign-flip tests vs 50%%; n = %d sessions',nSess); ...
    sprintf('45°: Full P = %s; On P = %s; Off P = %s',ptext(pB(1,1)),ptext(pB(1,2)),ptext(pB(1,3))); ...
    sprintf('135°: Full P = %s; On P = %s; Off P = %s',ptext(pB(2,1)),ptext(pB(2,2)),ptext(pB(2,3)))}, ...
    'EdgeColor','none','Interpreter','none','FontSize',9,'FitBoxToText','off');
end
