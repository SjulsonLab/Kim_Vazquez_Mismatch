function ax = figure1_axes(tag,fig,position)
if nargin < 2
    fig = figure('Color','w','Renderer','painters','Units','pixels', ...
        'Position',[50 50 560 440]);
    ax = axes('Parent',fig,'Tag',tag);
else
    ax = axes('Parent',fig,'Units','normalized','Position',position,'Tag',tag);
end
hold(ax,'on');
set(ax,'FontName','Arial','FontSize',11,'TickDir','out','LineWidth',1,'Box','off');
end
