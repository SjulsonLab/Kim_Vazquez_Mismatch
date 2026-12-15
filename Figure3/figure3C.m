function [ax,r] = figure3C(source,layout,varargin)
% Plot the four sets of held-out signed off-manifold projections.
% figure3C(dataRoot) computes the shared analysis from session files.
% Pass a results struct to reuse the same folds or call figure3C(dataRoot,[],Name,Value)
% to set analysis options from Figure3_fromSessions.
if nargin < 1, source=[]; end
r=figure3_panel_results(source,varargin{:});
[~,Y,~,~,pC]=figure3_summary(r);
nSess=size(Y,1);
if nargin < 2 || isempty(layout)
    fig=figure('Color','w','Units','pixels','Position',[60 60 760 540], ...
        'Visible',figure3_visibility(r),'Tag','Figure3C');
    layout=struct('figure',fig,'axes',[0.14 0.29 0.80 0.55],'note',[0.14 0.015 0.80 0.115]);
end
fig=layout.figure;
ax=axes(fig,'Position',layout.axes,'PositionConstraint','innerposition','Tag','Fig3_C');
hold(ax,'on');

pairLabels={'45 matched','135 matched','block I','block II'};
Scolor=[20 180 210]/255; Ccolor=[.43 .43 .43]; Dcolor=[236 29 127]/255;
colors=[Scolor;Ccolor;Dcolor];
for ip=1:4
    for ic=1:3
        x=4*(ip-1)+ic; values=Y(:,ic,ip);
        if ic==2
            plot(ax,x,0,'o','Color',Ccolor,'MarkerFaceColor','w','MarkerSize',7,'LineWidth',1.3);
        else
            scatter(ax,x+jitter(nSess,.10),values,34, ...
                'MarkerFaceColor',colors(ic,:),'MarkerEdgeColor',colors(ic,:),'MarkerFaceAlpha',.62);
            [m,e]=mean_and_error(values);
            errorbar(ax,x,m,e,'ko','MarkerFaceColor','w','LineWidth',1.3,'CapSize',7,'MarkerSize',7);
        end
    end
end
yline(ax,0,'k--','LineWidth',1);
for ip=1:3, xline(ax,4*ip,'k:','LineWidth',.7); end
set(ax,'XTick',reshape((1:3)'+4*(0:3),1,[]), ...
    'XTickLabel',repmat({'S','C','D'},1,4),'TickDir','out','Box','off','FontSize',10);
xlim(ax,[.35 15.65]);
ylabel(ax,{'Held-out off-manifold projection';'/ training D-S span'});
yl=ylim(ax); pad=diff(yl);
ylim(ax,[yl(1)-.14*pad yl(2)+.30*pad]);
for ip=1:4
    x=4*(ip-1)+2;
    text(ax,x,yl(1)-.07*pad,pairLabels{ip}, ...
        'HorizontalAlignment','center','FontWeight','bold','FontSize',9);
    text(ax,x,yl(2)+.04*pad,sprintf('S < C: P = %s\nD > C: P = %s',ptext(pC(ip,1)),ptext(pC(ip,2))), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8);
end
title(ax,{'C  Signed context projections';'Mean ± SEM'},'FontSize',12);
annotation(fig,'textbox',layout.note,'String', ...
    {sprintf('One-sided session sign-flip tests; n = %d sessions',nSess); ...
    'S = standard; C = held-out control reference; D = deviant.'}, ...
    'EdgeColor','none','Interpreter','none','FontSize',9,'FitBoxToText','off');
end
