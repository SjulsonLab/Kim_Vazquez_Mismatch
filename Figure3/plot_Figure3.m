function [fig,ax]=plot_Figure3(results,varargin)
% Render the equal-width decoding (B) and projection (C) panels.
% Pass results from Figure3_fromSessions and optionally saveFig and outdir.
visible=figure3_visibility(results);
p=inputParser;
addParameter(p,'visible',visible,@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'saveFig',false,@(x)islogical(x)&&isscalar(x));
addParameter(p,'outdir','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
parse(p,varargin{:}); prm=p.Results;
if prm.saveFig&&strlength(string(prm.outdir))==0
    error('Fig3:OutputDirectory','Specify outdir when saveFig=true.');
end
summary=figure3_summary(results);
fig=figure('Color','w','Units','pixels','Position',[60 60 1500 540], ...
    'Visible',prm.visible,'Tag','Figure3');
% Fix the inner axes rectangles so different labels cannot change widths.
panelWidth=0.40; panelHeight=0.55;
layoutB=struct('figure',fig,'axes',[0.07 0.29 panelWidth panelHeight], ...
    'note',[0.07 0.015 panelWidth 0.115]);
layoutC=struct('figure',fig,'axes',[0.57 0.29 panelWidth panelHeight], ...
    'note',[0.57 0.015 panelWidth 0.115]);
ax.B=figure3B(results,layoutB);
ax.C=figure3C(results,layoutC);
fig.UserData=struct('panelBSource','summary.fig3D','panelCSource','summary.fig3B', ...
    'nSessions',numel(summary.sessName),'sessionNames',{summary.sessName});
if prm.saveFig
    if ~exist(prm.outdir,'dir'), mkdir(prm.outdir); end
    exportgraphics(fig,fullfile(prm.outdir,'Figure3.pdf'),'ContentType','vector');
    exportgraphics(fig,fullfile(prm.outdir,'Figure3.png'),'Resolution',300);
end
end
