function [ax,results] = figure1D(source,ax,varargin)
% Plot the paired session-average standard, control and deviant rates in D.
% [ax,results] = figure1D('/path/to/MMN') computes rates from session files.
% With no input, use the repository's data folder. Pass a results struct
% from figure1C, figure1E or Figure1_fromSessions to reuse the same rates.
if nargin < 1
    source = [];
end
results = figure1_analyze_sessions('firingRates',source,[],varargin{:});
if nargin < 2 || isempty(ax)
    ax = figure1_axes('Fig1_D');
end
colors = figure1_colors();
T = results.sessionSummary;
stats = results.stats.D;

data=[T.MeanS T.MeanC T.MeanD]; n=size(data,1);
jitter=linspace(-0.06,0.06,n)'; if n==1, jitter=0; end
for i=1:n
    plot(ax,(1:3)+jitter(i),data(i,:),'-','Color',[0.8 0.8 0.8],'LineWidth',0.7);
end
for i=1:3
    scatter(ax,i+jitter,data(:,i),30,colors(i,:),'filled');
    errorbar(ax,i,mean(data(:,i)),finite_sem(data(:,i)),'ko','MarkerFaceColor',colors(i,:), ...
        'MarkerSize',7,'LineWidth',1.3,'CapSize',7);
end
xlim(ax,[0.5 3.5]); set(ax,'XTick',1:3,'XTickLabel',{'S','C','D'});
ylabel(ax,'Population-average firing rate (spikes/s)');
upper=max(data(:)); span=max(upper,1); yBase=upper+0.12*span;
pairs=[1 2;2 3;1 3];
for i=1:3
    y=yBase+(i-1)*0.14*span;
    plot(ax,[pairs(i,1) pairs(i,1) pairs(i,2) pairs(i,2)], ...
        [y y+0.025*span y+0.025*span y],'k-','LineWidth',0.7);
    text(ax,mean(pairs(i,:)),y+0.03*span,['p = ' p_text(stats.pHolm(i))], ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'Tag','Fig1_D_p');
end
ylim(ax,[0 yBase+0.46*span]);
title(ax,{sprintf('n = %d sessions; mean +/- SEM',n);'Paired t-test; Holm p'},'FontSize',10,'FontWeight','normal');
end
