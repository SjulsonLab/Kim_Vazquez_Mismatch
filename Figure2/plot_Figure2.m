function [fig,ax]=plot_Figure2(r)
% Top row: A (three views) and B. Bottom: blank C and standard/deviant D.
fig=figure('Color','w','Units','pixels','Position',[40 40 1600 900], ...
    'Visible',r.params.visible,'Tag','Figure2');
% The three views in A share the same physical plot-box size.
figPosition=get(fig,'Position'); aWidth=0.19; aHeight=aWidth*figPosition(3)/figPosition(4);
summaryWidth=0.23;
layoutA=struct('figure',fig,'axes',[0.05 0.58 aWidth aHeight; ...
    0.255 0.58 aWidth aHeight;0.46 0.58 aWidth aHeight],'note',[0.05 0.965 0.66 0.03]);
ax.A=figure2A(r,layoutA);
layoutB=struct('figure',fig,'axes',[0.73 0.58 summaryWidth aHeight], ...
    'tests',[0.73 0.455 summaryWidth 0.085]);
ax.B=figure2B(r,layoutB);

ax.C=axes(fig,'Position',[0.05 0.11 0.22 0.28],'Tag','Fig2_C'); axis(ax.C,'off');
title(ax.C,'C','FontSize',13,'FontWeight','bold'); % Empty Illustrator area.

layoutD=struct('figure',fig,'axes',[0.40 0.11 summaryWidth 0.245;0.40+0.33 0.11 summaryWidth 0.245], ...
    'heading',[0.37 0.405 0.61 0.04],'tests',[0.37 0.02 0.61 0.06]);
ax.D=figure2D(r,layoutD);
end
