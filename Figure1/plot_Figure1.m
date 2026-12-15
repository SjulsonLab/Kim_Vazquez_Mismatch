function [fig,ax] = plot_Figure1(results)
% Render the combined A-F figure, including the blank Illustrator panel A.
% Saved results can be re-rendered without loading spikes or fitting decoders:
% S=load('Figure1_results.mat'); plot_Figure1(S.results);
prm=results.params;
fig=figure('Color','w','Renderer','painters','Units','pixels', ...
    'Position',[50 50 1440 850],'Visible',prm.visible,'Tag','Figure1');
set(fig,'PaperUnits','inches','PaperSize',[14.4 8.5],'PaperPosition',[0 0 14.4 8.5]);
ax.A=figure1_axes('Fig1_A',fig,[0.065 0.61 0.245 0.29]);
axis(ax.A,'off'); % Intentionally empty: panel A will be supplied in Illustrator.
ax.B=figure1_axes('Fig1_B',fig,[0.375 0.60 0.245 0.30]);
figure1B(ax.B);
ax.C=figure1_axes('Fig1_C',fig,[0.71 0.61 0.26 0.29]);
figure1C(results,ax.C);
ax.D=figure1_axes('Fig1_D',fig,[0.065 0.155 0.245 0.29]);
figure1D(results,ax.D);
ax.E=gobjects(1,3);
for i=1:3
    ax.E(i)=figure1_axes(sprintf('Fig1_E%d',i),fig,[0.345+(i-1)*0.10 0.20 0.095 0.20]);
end
figure1E(results,ax.E);
ax.F=figure1_axes('Fig1_F',fig,[0.71 0.155 0.26 0.29]);
figure1F(results,ax.F);
labels={'A','B','C','D','E','F'};
positions=[0.035 0.93;0.345 0.93;0.68 0.93;0.035 0.49;0.345 0.49;0.68 0.49];
for i=1:6
    annotation(fig,'textbox',[positions(i,:) 0.025 0.04],'String',labels{i}, ...
        'EdgeColor','none','FontWeight','bold','FontSize',17,'Margin',0,'Tag',['Fig1_label_' labels{i}]);
end
headings={'MMN model','Response-index distributions','Session-average firing rates','Response polarity','Deviant-standard decoding'};
headingPos=[0.375 0.925;0.71 0.925;0.065 0.485;0.385 0.485;0.71 0.485];
for i=1:numel(headings)
    annotation(fig,'textbox',[headingPos(i,:) 0.27 0.035],'String',headings{i}, ...
        'EdgeColor','none','FontSize',12,'Margin',0);
end
annotation(fig,'textbox',[0.345 0.14 0.30 0.055], ...
    'String',{'Light green: positive; dark green: negative','Gray: zero difference; each case = unit x orientation'}, ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',9,'Margin',0);
if prm.saveFig
    if ~exist(results.outdir,'dir'), mkdir(results.outdir); end
    exportgraphics(fig,fullfile(results.outdir,'Figure1.pdf'),'ContentType','vector');
    exportgraphics(fig,fullfile(results.outdir,'Figure1.png'),'Resolution',300);
end
end
