function [ax,r] = figure2D(source,layout,varargin)
% Plot the standard and deviant full-space and on-manifold gains.
% figure2D(dataRoot) computes Figure 2 from processed session files.
% Pass the results struct to reuse the analysis for another panel.
% The panels share a seeded run to preserve the original trial draws.
% Use figure2D(dataRoot,[],'circularStatsPath',circStatPath) if CircStat is off the MATLAB path.
if nargin < 1, source=[]; end
r=figure2_panel_results(source,varargin{:});
standalone=nargin < 2 || isempty(layout);
if standalone
    fig=figure('Color','w','Units','pixels','Position',[40 40 930 530], ...
        'Visible',r.params.visible,'Tag','Figure2D');
    layout=struct('figure',fig,'axes',[0.12 0.23 0.31 0.56;0.58 0.23 0.31 0.56], ...
        'heading',[0.08 0.85 0.84 0.10],'tests',[0.085 0.045 0.82 0.105]);
end
fig=layout.figure;
ax=gobjects(1,2);
T=r.sessionSummary.D;
hasFull=all(ismember({'FullStandard','FullDeviant'},T.Properties.VariableNames))&& ...
    isfield(r.stats,'DFull')&&isfield(r.stats,'DFullVsOn');
v=[T.Standard;T.Deviant;1];
if hasFull
    v=[v;T.FullStandard;T.FullDeviant];
else
    warning('Fig2:FullspaceUnavailable',['This result has no full-space data. Rerun Figure2_fromSessions ' ...
        'to add FULL dimensions; existing ON data are displayed.']);
end
v=v(isfinite(v)); low=min(v); high=max(v); pad=max(0.06,0.16*(high-low));
pd=selected_p(r.stats.D,r.params.pAdjustment);
if hasFull
    pf=selected_p(r.stats.DFull,r.params.pAdjustment);
    pp=selected_p(r.stats.DFullVsOn,r.params.pAdjustment);
end
for j=1:2
    a=axes(fig,'Position',layout.axes(j,:),'Tag',sprintf('Fig2_D%d',j));
    hold(a,'on'); ax(j)=a;
    if j==1, values=T.Standard; c=[20 180 210]/255; label='Standard'; fullName='FullStandard';
    else, values=T.Deviant; c=[1 0 1]; label='Deviant'; fullName='FullDeviant'; end
    if hasFull
        full=T.(fullName);
        for k=1:numel(full)
            if isfinite(full(k))&&isfinite(values(k))
                plot(a,[1 2],[full(k) values(k)],'-','Color',[.82 .82 .82],'HandleVisibility','off');
            end
        end
        dot_mean(a,1,full,[.4 .4 .4]); dot_mean(a,2,values,c);
        yline(a,1,'k--'); xlim(a,[.5 2.5]);
        set(a,'XTick',[1 2],'XTickLabel',{'Full','On-manifold'});
        ylim(a,[low-pad high+2.8*pad]);
        text(a,1,high+.35*pad,['P = ' ptext(pf(j))],'HorizontalAlignment','center','FontSize',8,'Tag','Fig2_D_full_vs_control');
        text(a,2,high+.35*pad,['P = ' ptext(pd(j))],'HorizontalAlignment','center','FontSize',8,'Tag','Fig2_D_on_vs_control');
        y=high+1.25*pad;
        plot(a,[1 1 2 2],[y-.12*pad y y y-.12*pad],'k-','HandleVisibility','off');
        text(a,1.5,y+.18*pad,['Full vs ON: P = ' ptext(pp(j))], ...
            'HorizontalAlignment','center','FontSize',8,'Tag','Fig2_D_full_vs_on');
        title(a,label,'FontSize',10);
    else
        dot_mean(a,1,values,c); yline(a,1,'k--'); xlim(a,[.5 1.5]);
        set(a,'XTick',1,'XTickLabel',{label}); ylim(a,[low-pad high+pad]);
        title(a,{[label ' vs control'];['P = ' ptext(pd(j))]},'FontSize',10);
    end
    set(a,'TickDir','out','FontSize',10,'Box','off');
    if j==1, ylabel(a,{'Response magnitude';'relative to matched control'}); end
end
heading='D  Full and on-manifold response magnitude';
tests='Point labels: one-sample t-test vs 1; bracket: paired Full vs ON';
if ~hasFull, heading='D  On-manifold response magnitude'; tests='Two-sided one-sample t-test vs 1'; end
annotation(fig,'textbox',layout.heading,'String', ...
    {heading;[unit_label(r.params.statisticalUnit,true) ', mean ± SEM']}, ...
    'EdgeColor','none','FontSize',11,'FontWeight','bold','HorizontalAlignment','center');
if standalone
    cohortText=sprintf('D: %d sessions / %d mouse IDs',r.metadata.nDSessions,r.metadata.nDAnimals);
else
    cohortText=sprintf('B: %d sessions / %d mouse IDs; D: %d / %d',r.metadata.nBSessions, ...
        r.metadata.nBAnimals,r.metadata.nDSessions,r.metadata.nDAnimals);
end
annotation(fig,'textbox',layout.tests,'String', ...
    {[tests '; two-sided, ' adjustment_label(r.params.pAdjustment) ' P']; ...
    cohortText}, ...
    'EdgeColor','none','FontSize',8,'HorizontalAlignment','center');
end
