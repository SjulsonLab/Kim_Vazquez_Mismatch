function [ax,results] = figure1C(source,ax,varargin)
% Plot the standard and deviant firing-rate index distributions in panel C.
% [ax,results] = figure1C('/path/to/MMN') computes rates from session files.
% With no input, use the repository's data folder. For custom settings,
% use figure1C(dataRoot,[],'rngSeed',1). Pass results to reuse the rates.
if nargin < 1
    source = [];
end
results = figure1_analyze_sessions('firingRates',source,[],varargin{:});
if nargin < 2 || isempty(ax)
    ax = figure1_axes('Fig1_C');
end
colors = figure1_colors();
colS = colors(1,:);
colD = colors(3,:);
T = results.unitTable;

s=normalized_index([T.FR_s2;T.FR_s6],[T.FR_c2;T.FR_c6]);
d=normalized_index([T.FR_d2;T.FR_d6],[T.FR_c2;T.FR_c6]);
edges=linspace(-1,1,36); hS=zeros(1,35); hD=hS;
if ~isempty(s), hS=histcounts(s,edges,'Normalization','pdf'); end
if ~isempty(d), hD=histcounts(d,edges,'Normalization','pdf'); end
offset=max([hS hD 1])*1.25;
draw_hist(ax,edges,hS,offset,colS); draw_hist(ax,edges,hD,0,colD);
xline(ax,0,'k--','LineWidth',1);
if ~isempty(s), xline(ax,mean(s),'--','Color',colS); end
if ~isempty(d), xline(ax,mean(d),'--','Color',colD); end
xlim(ax,[-1 1]); ylim(ax,[0 offset+max([hS 1])*1.25]);
set(ax,'XTick',[-1 0 1],'YTick',[0 offset],'YTickLabel',{'D','S'});
xlabel(ax,{'Response index';'(S-C)/(S+C) or (D-C)/(D+C)'}); ylabel(ax,'Density (offset)');
title(ax,sprintf('n = %d S cases; %d D cases',numel(s),numel(d)),'FontSize',10,'FontWeight','normal');
end

function draw_hist(ax,edges,height,baseline,color)
x=reshape([edges(1:end-1);edges(2:end)],1,[]);
y=reshape([height;height],1,[])+baseline;
plot(ax,x,y,'Color',color,'LineWidth',1.7);
plot(ax,edges([1 end]),[baseline baseline],'Color',color,'LineWidth',1);
end

function x=normalized_index(a,b)
x=(a-b)./(a+b); x=x(isfinite(x));
end
