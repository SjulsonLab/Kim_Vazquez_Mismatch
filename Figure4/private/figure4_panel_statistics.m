function [reports,output]=figure4_panel_statistics(ax,overrides,emit)
% Report the statistics that accompany the exact supplied axes.
reports=struct();
for key={'B','C','D','E'}
    name=key{1};
    u=ax.(name).UserData;
    if isfield(overrides,name)
        r=overrides.(name);
        rSource='Explicit statistics report';
    elseif isstruct(u) && isfield(u,'statisticsReport')
        r=u.statisticsReport;
        rSource='Supplied axes statisticsReport';
    else
        r=struct('status','No numerical statistics supplied for this panel.');
        rSource='Unavailable';
    end
    if istable(r), r=struct('table',r); end
    if ~isstruct(r) || ~isscalar(r)
        error('Fig4:StatisticsReport','Panel %s statistics must be a scalar struct or table.',name);
    end
    r.statisticsProvenance=rSource;
    reports.(name)=r;
end
output=evalc('print_reports(reports);');
if emit, fprintf('%s',output); end
end

function print_reports(reports)
fprintf('\nFIGURE 4 PANEL STATISTICS\n');
for key={'B','C','D','E'}
    name=key{1}; fprintf('\n========== Figure 4%s ==========\n',name);
    print_block(reports.(name),'');
end
end
function print_block(r,label)
if ~isempty(label), fprintf('\n%s\n',label); end
for key={'statisticsProvenance','status','sourceFunction','note','nCases','nSessions'}
    if isfield(r,key{1}), fprintf('%s: %s\n',key{1},value_text(r.(key{1}))); end
end
if isfield(r,'roundedPlotAnnotations')
    fprintf('Rounded plot annotations ONLY (not complete numerical results):\n');
    for k=1:numel(r.roundedPlotAnnotations)
        fprintf('  %s\n',char(r.roundedPlotAnnotations(k)));
    end
end
for key={'table','statistics','pooled'}
    if isfield(r,key{1})&&istable(r.(key{1})), print_table(r.(key{1}),key{1}); end
end
if isfield(r,'ranova')
    R=r.ranova;
    if isfield(R,'status')&&istable(R.status), print_table(R.status,'ANOVA model status'); end
    for key={'orientation_manifold_opto','manifold_opto_orientation_averaged','manifold_opto_session_orientation'}
        if ~isfield(R,key{1}), continue; end
        m=R.(key{1}); fprintf('\nRepeated-measures ANOVA: %s (S/D averaged first)\n',key{1});
        for field={'status','nSubjects','subjectUnit','nSessions','nMice','errorIdentifier','errorMessage'}
            if isfield(m,field{1}), fprintf('  %s: %s\n',field{1},value_text(m.(field{1}))); end
        end
        if isfield(m,'effects'), print_table(m.effects,'ANOVA effects'); end
    end
    fprintf('Session x orientation models treat repeated angles as independent cases; mouse/session nesting is unmodeled.\n');
end
if isfield(r,'relatedMagnitude')
    print_block(r.relatedMagnitude,'RELATED ABSOLUTE-PROJECTION ANALYSIS');
end
end
function print_table(T,label)
fprintf('\n%s (%d rows)\n',label,height(T));
for i=1:height(T)
    pieces=cell(1,width(T));
    for j=1:width(T)
        key=T.Properties.VariableNames{j}; pieces{j}=[key '=' value_text(T.(key)(i,:))];
    end
    fprintf('  %s\n',strjoin(pieces,'; '));
end
end
function s=value_text(v)
if isnumeric(v)||islogical(v), s=strtrim(sprintf('%.12g ',double(v)));
else, s=char(strjoin(string(v(:)),' | ')); end
end
