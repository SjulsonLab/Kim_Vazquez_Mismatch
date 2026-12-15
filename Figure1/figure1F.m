function [ax,results] = figure1F(source,ax,varargin)
% Plot actual-minus-shuffled standard-deviant decoding in panel F.
% [ax,results] = figure1F('/path/to/MMN') fits the decoder from session files.
% With no input, use the repository's data folder. For custom settings use
% figure1F(dataRoot,[],'decoderOptions',options). Pass results to replot.
if nargin < 1
    source = [];
end
results = figure1_analyze_sessions('decoder',source,[],varargin{:});
if nargin < 2 || isempty(ax)
    ax = figure1_axes('Fig1_F');
end
T = results.decoderSummary;
stats = results.stats.FvsShuffle;

data=T{:,{'IndexAggregate','IndexFull','IndexPositive','IndexNegative','IndexMixed'}};
colors=[0.55 0.55 0.55;0 0 0;0.2 0.8 0.2;0 0.5 0;0 0.65 0.65];
for i=1:5
    y=data(:,i); y=y(isfinite(y)); n=numel(y);
    jitter=linspace(-0.1,0.1,n)'; if n==1, jitter=0; end
    if n>0
        scatter(ax,i+jitter,y,28,colors(i,:),'filled');
        errorbar(ax,i,mean(y),finite_sem(y),'ko','MarkerFaceColor',colors(i,:), ...
            'MarkerSize',6,'LineWidth',1.2,'CapSize',6);
    end
end
yline(ax,0,'k--');
set(ax,'XTick',1:5,'XTickLabel',{'Average activity','Full','MMN pos','MMN neg','50/50 mix'});
xtickangle(ax,25); xlim(ax,[0.5 5.5]); ylabel(ax,'Accuracy index (actual - shuffle)');
finite=data(isfinite(data));
if isempty(finite), low=0; high=0.1; else, low=min([0;finite]); high=max([0;finite]); end
span=max(high-low,0.1); top=high+0.13*span;
for i=1:5
    text(ax,i,top,{['p = ' p_text(stats.pHolm(i))];sprintf('n = %d',stats.nSessions(i))}, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8,'Tag','Fig1_F_p');
end
ylim(ax,[low-0.10*span top+0.28*span]);
title(ax,{sprintf('n = %d sessions; mean +/- SEM',height(T));'t-test versus shuffle; Holm p'}, ...
    'FontSize',10,'FontWeight','normal');
end
