function ax = figure1B(ax)
% Plot the model schematic in panel B. Call figure1B to open it by itself.
if nargin < 1 || isempty(ax)
    ax = figure1_axes('Fig1_B');
end
colors = figure1_colors();
colS = colors(1,:);
colC = colors(2,:);
colD = colors(3,:);

x=linspace(-1,4,1000); muS=0.45; muD=1.55; control=1; baseS=1.5;
plot(ax,x,baseS+0.72*exp(-(x-muS).^2/(2*0.1^2)),'Color',colS,'LineWidth',2.5);
plot(ax,x,0.82*exp(-(x-muD).^2/(2*0.15^2)),'Color',colD,'LineWidth',2.5);
plot(ax,[-1 4],[baseS baseS],'Color',colS,'LineWidth',1);
plot(ax,[-1 4],[0 0],'Color',colD,'LineWidth',1);
positions=[muS control muD]; colors=[colS;colC;colD];
for i=1:3
    plot(ax,[positions(i) positions(i)],[-0.33 2.48],'--','Color',colors(i,:),'LineWidth',1.2);
end
text(ax,-0.2,1.6,'S','Color',colS,'FontSize',18,'FontWeight','bold');
text(ax,-0.2,0.1,'D','Color',colD,'FontSize',18,'FontWeight','bold');
text(ax,control,2.05,'Control','Color',colC,'HorizontalAlignment','center','FontSize',11);
bracket(ax,muS,control,-0.15,'SSA');
bracket(ax,control,muD,-0.28,'DD');
bracket(ax,muS,muD,-0.55,'MMN');
xlim(ax,[-0.3 2.3]); ylim(ax,[-0.85 2.6]); axis(ax,'off');
end

function bracket(ax,x1,x2,y,label)
plot(ax,[x1 x1 x2 x2],[y y+0.045 y+0.045 y],'k-','LineWidth',1.4);
text(ax,(x1+x2)/2,y-0.065,label,'HorizontalAlignment','center','VerticalAlignment','top','FontSize',10);
end
