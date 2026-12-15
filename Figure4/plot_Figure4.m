function [fig,ax,panelStatistics]=plot_Figure4(sources,varargin)
% Assemble Figure 4 from native axes or FIG files for B, C, D and E.
% A and F are reserved for artwork. With D omitted, export a B/C/E preview.
% Statistics are read from the supplied axes or explicit reports.

if ~isstruct(sources) || ~isscalar(sources) || ~all(isfield(sources,{'B','C','E'}))
    error('Fig4:Sources','Pass native sources for panels B, C and E, and D when available.');
end
p=inputParser;
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'outdir',fullfile(fileparts(mfilename('fullpath')),'Figure4_results'), ...
    @(x)ischar(x)||(isstring(x)&&isscalar(x)));
addParameter(p,'saveFig',false,@(x)islogical(x)&&isscalar(x));
addParameter(p,'printStats',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'statisticsSources',struct(),@(x)isstruct(x)&&isscalar(x));
parse(p,varargin{:});
prm=p.Results;
stem='Figure4';
if ~isfield(sources,'D') || isempty(sources.D), stem='Figure4_BCE'; end

fig=figure('Color','w','Units','pixels','Position',[40 40 1600 950], ...
    'Visible',prm.visible,'Tag',stem);
pos.A=[0.04 0.57 0.31 0.33];
panelWidth=0.26;
pos.B=[0.395 0.57 panelWidth 0.33];
pos.C=[0.70 0.57 panelWidth 0.33];
pos.D=[0.055 0.095 panelWidth 0.325];
pos.E=[0.405 0.095 panelWidth 0.325];
pos.F=[0.765 0.095 0.195 0.325];
metadata=struct('layout',pos,'panels',struct());
try
    for key={'A','B','C','D','E','F'}
        name=key{1};
        box=pos.(name);
        if isfield(sources,name) && ismember(name,'BCDE') && ~isempty(sources.(name))
            [ax.(name),metadata.panels.(name)]=place_panel(fig,sources.(name),box,name);
        else
            ax.(name)=axes(fig,'Position',box,'Tag',['Fig4_' name],'Box','off');
            axis(ax.(name),'off');
            metadata.panels.(name)=struct('kind','no supplied source');
        end
        annotation(fig,'textbox',[max(0,box(1)-0.025) box(2)+box(4)+0.035 0.03 0.03], ...
            'String',name,'EdgeColor','none','FontWeight','bold','FontSize',16, ...
            'Margin',0,'Tag',['Fig4_label_' name]);
    end
    [panelStatistics,statisticsText]=figure4_panel_statistics(ax,prm.statisticsSources,prm.printStats);
    metadata.statistics=panelStatistics;
    fig.UserData=metadata;
    if prm.saveFig
        if ~isfolder(prm.outdir), mkdir(prm.outdir); end
        stem=fullfile(prm.outdir,stem);
        exportgraphics(fig,[stem '.pdf'],'ContentType','vector');
        exportgraphics(fig,[stem '.png'],'Resolution',300);
        savefig(fig,[stem '.fig']);
        save([stem '_statistics.mat'],'panelStatistics','statisticsText');
        fid=fopen([stem '_statistics.txt'],'w');
        if fid<0, error('Fig4:StatisticsFile','Could not write the Figure 4 statistics report.'); end
        closeReport=onCleanup(@()fclose(fid));
        fprintf(fid,'%s',statisticsText);
    end
catch ME
    close(fig);
    rethrow(ME);
end
end

function [ax,info]=place_panel(fig,source,position,name)
if (ischar(source) && isrow(source)) || (isstring(source) && isscalar(source))
    path=char(source);
    [~,~,ext]=fileparts(path);
    if ~strcmpi(ext,'.fig') || ~isfile(path)
        error('Fig4:NativeSource','Panel %s needs an existing FIG file or native axes.',name);
    end
    loaded=openfig(path,'new','invisible');
    closeSource=onCleanup(@()close(loaded));
    source=loaded;
    info=struct('kind','native axes from FIG file','file',path);
else
    info=struct('kind','native axes from handle');
end
if isscalar(source) && isgraphics(source,'figure')
    available=findall(source,'Type','axes');
    tags={['Fig4_source_' name],['Fig4_' name]};
    if name=='D', tags{end+1}='Fig4_source_D_signedProjection'; end
    tagged=available(ismember({available.Tag},tags));
    if numel(tagged)==1
        source=tagged;
    elseif numel(available)==1
        source=available;
    else
        error('Fig4:Axes','Pass the desired axes handle for panel %s.',name);
    end
end
if ~isscalar(source) || ~isgraphics(source,'axes')
    error('Fig4:NativeSource','Panel %s needs a native axes, figure or FIG file.',name);
end
ax=copyobj(source,fig);
set(ax,'Units','normalized','PositionConstraint','innerposition','Position',position, ...
    'Tag',['Fig4_' name],'Box','off','FontSize',10,'TickDir','out');
originalTitle=ax.Title.String;
if ischar(originalTitle), title(ax,strrep(originalTitle,'; ',newline),'FontSize',9); end
end
