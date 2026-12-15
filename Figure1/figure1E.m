function [ax,results] = figure1E(source,ax,varargin)
% Plot the DD, SSA and MMN response-polarity pies in panel E.
% [ax,results] = figure1E('/path/to/MMN') computes rates from session files.
% With no input, use the repository's data folder. Pass a results struct
% from figure1C, figure1D or Figure1_fromSessions to reuse the same rates.
if nargin < 1
    source = [];
end
results = figure1_analyze_sessions('firingRates',source,[],varargin{:});
if nargin < 2 || isempty(ax)
    fig = figure('Color','w','Renderer','painters','Units','pixels', ...
        'Position',[50 50 720 320]);
    ax = gobjects(1,3);
    for i = 1:3
        ax(i) = figure1_axes(sprintf('Fig1_E%d',i),fig,[0.055+(i-1)*0.30 0.19 0.27 0.71]);
    end
    annotation(fig,'textbox',[0.12 0.02 0.76 0.12], ...
        'String',{'Light green: positive; dark green: negative','Gray: zero difference; each case = unit x orientation'}, ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',9);
end
names = {'DD','SSA','MMN'};
for i = 1:3
    polarity_panel(ax(i),results.unitTable,i);
    title(ax(i),names{i},'FontWeight','normal','FontSize',11);
end
end

function polarity_panel(ax,T,which)
switch which
    case 1, diff=[T.FR_d2-T.FR_c2;T.FR_d6-T.FR_c6];
    case 2, diff=[T.FR_c2-T.FR_s2;T.FR_c6-T.FR_s6];
    case 3, diff=[T.FR_d2-T.FR_s2;T.FR_d6-T.FR_s6];
end
diff=diff(isfinite(diff)); counts=[sum(diff>0) sum(diff<0) sum(diff==0)];
colors=[0.5 0.9 0.5;0 0.4 0;0.65 0.65 0.65];
if sum(counts)==0
    axis(ax,'off'); text(ax,0.5,0.5,'No valid cases','Units','normalized','HorizontalAlignment','center'); return;
end
valid=find(counts>0);
labels=arrayfun(@(i)sprintf('%.1f%%',100*counts(i)/sum(counts)),valid,'UniformOutput',false);
h=pie(ax,counts(valid),labels); patches=h(isgraphics(h,'patch'));
% pie returns patch/text pairs in the same order as its input values.
for i=1:numel(patches), set(patches(i),'FaceColor',colors(valid(i),:),'EdgeColor','w'); end
texts=findobj(h,'Type','text'); set(texts,'FontSize',9);
axis(ax,'equal'); axis(ax,'off');
text(ax,0.5,-0.03,sprintf('n = %d',sum(counts)),'Units','normalized','HorizontalAlignment','center','FontSize',9);
end
