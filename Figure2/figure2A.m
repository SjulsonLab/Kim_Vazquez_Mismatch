function [ax,r] = figure2A(source,layout,varargin)
% Plot the three example stimulus trajectory views.
% figure2A(dataRoot) computes Figure 2 from processed session files.
% Pass the results struct to reuse the analysis for another panel.
% The panels share a seeded run to preserve the original trial draws.
% Example: figure2A(dataRoot,[],'exampleSession',10,'circularStatsPath',circStatPath).
if nargin < 1, source=[]; end
r=figure2_panel_results(source,varargin{:});
if nargin < 2 || isempty(layout)
    fig=figure('Color','w','Units','pixels','Position',[40 40 1080 410], ...
        'Visible',r.params.visible,'Tag','Figure2A');
    p=get(fig,'Position'); width=0.25; height=width*p(3)/p(4);
    layout=struct('figure',fig,'axes',[0.075 0.17 width height; ...
        0.38 0.17 width height;0.685 0.17 width height],'note',[0.075 0.94 0.86 0.05]);
end
fig=layout.figure;
orange=[1 0.5 0]; blue=[0 0 1];
colors=[1 0 0;orange;0 1 0;0 0.5 0;0 0.5 1;blue;0.5 0 1;1 0 1];
ax=gobjects(1,3);
E=r.example; ids=E.StimulusIDs(:);
xyAll=reshape(permute(E.MeanProjection(:,1:2,:),[1 3 2]),[],2);
xyAll=xyAll(all(isfinite(xyAll),2),:);
if isempty(xyAll), error('Fig2:Plot','No finite example projections.'); end
rayLength=max(sqrt(sum(xyAll.^2,2))); if rayLength==0, rayLength=1; end
for view=1:3
    a=axes(fig,'Position',layout.axes(view,:),'Tag',sprintf('Fig2_A%d',view)); hold(a,'on'); ax(view)=a;
    if view==1, show=1:8; else, show=[2 6 -2 60]; end
    for sid=show
        k=find(ids==sid,1); xy=squeeze(E.MeanProjection(k,1:2,:));
        ori=sid; if sid==-2, ori=2; elseif sid==60, ori=6; end
        c=colors(ori,:); style='-'; marker='o';
        if sid<0, style='--'; marker='^'; elseif sid>8, style=':'; marker='s'; end
        if view==1
            if ~ismember(sid,[2 6]), c=0.82+0.18*c; end
        elseif view==2
            if sid>0&&sid<=8, c=0.8+0.2*c; end
        else
            c=0.8+0.2*c;
        end
        plot(a,xy(1,:),xy(2,:),style,'Color',c,'LineWidth',1.8, ...
            'DisplayName',condition_name(sid));
        plot(a,xy(1,1),xy(2,1),marker,'Color',c,'MarkerFaceColor','w','MarkerSize',4,'HandleVisibility','off');
        plot(a,xy(1,end),xy(2,end),marker,'Color',c,'MarkerFaceColor',c,'MarkerSize',6,'HandleVisibility','off');
    end
    if view==3
        add_direction(a,E,2,orange,'-',rayLength);
        add_direction(a,E,6,blue,'-',rayLength);
        add_direction(a,E,60,blue,':',rayLength);
        add_direction(a,E,-2,orange,'--',rayLength);
    end
    xline(a,0,':','Color',[0.75 0.75 0.75],'HandleVisibility','off');
    yline(a,0,':','Color',[0.75 0.75 0.75],'HandleVisibility','off');
    xlabel(a,'Orientation PC1');
    if view==1
        ylabel(a,'Orientation PC2');
    else
        yticklabels(a,[]); % Shared y-scale; leave room for closely spaced views.
    end
    set(a,'TickDir','out','FontSize',10,'Box','off', ...
        'PositionConstraint','innerposition','DataAspectRatio',[1 1 1], ...
        'PlotBoxAspectRatio',[1 1 1]);
end
% Common origin-centered limits include every trajectory and direction ray.
for a=ax, xlim(a,[-1.1 1.1]*rayLength); ylim(a,[-1.1 1.1]*rayLength); end
title(ax(1),'A  Control block','FontSize',11);
title(ax(2),'Oddball block I','FontSize',11);
title(ax(3),'Oddball block I: directions','FontSize',11);
annotation(fig,'textbox',layout.note,'String', ...
    sprintf('Example: %s (session-list index %d); %.0f-ms bins, start %.2f to %.2f s', ...
    char(E.Session),E.SessionListIndex,E.TimeBinWidth*1000,E.TimeStarts(1),E.TimeStarts(end)), ...
    'EdgeColor','none','Interpreter','none','FontSize',10);
end

function add_direction(a,E,sid,c,style,rayLength)
% Mean stimulus-period direction, with a common length for visual comparison.
% This is a descriptive PC1/PC2 ray; B uses the separate seven-PC decoder.
i=find(E.StimulusIDs==sid,1);
stimulusBins=E.TimeStarts(:)>=-1e-12 & E.TimeStarts(:)+E.TimeBinWidth<=0.5+1e-12;
if ~any(stimulusBins), return; end
xy=reshape(E.MeanProjection(i,1:2,stimulusBins),2,[]);
direction=mean(xy,2); magnitude=norm(direction);
if magnitude<=eps(max(1,rayLength)), return; end
tip=rayLength*direction/magnitude;
plot(a,[0 tip(1)],[0 tip(2)],style,'Color',c,'LineWidth',2.2, ...
    'HandleVisibility','off','Tag','Fig2_direction_ray','UserData',sid);
end

function label=condition_name(sid)
if sid==-2
    label='D45';
elseif sid==60
    label='S135';
else
    label=sprintf('C%.1f',sid*22.5);
end
end
