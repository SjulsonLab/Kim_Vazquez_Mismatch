function report=Fig4_C_statistics(S)
% Export EXISTING Figure4C tests, without rerunning normality/null/t tests.
nulls={'D_closeToS_null','S_closeToD_null','D_closeToS_frac_null','S_closeToD_frac_null', ...
    'panel1_D_vs_C_null','panel1_S_vs_C_null'};
rows=cell(0,1);
for k=1:numel(nulls)
    if ~isfield(S,nulls{k}), continue; end
    v=S.(nulls{k});
    rows{end+1,1}=struct('Comparison',string(nulls{k}),'Test',string(v.test), ...
        'ExperimentalUnit',"session (orientations averaged)",'N',v.n,'NNull',v.nNull, ...
        'Effect',v.obsMean,'PValue',v.p_two,'PLow',v.p_low,'PHigh',v.p_high); %#ok<AGROW>
end
adaptive={'D_closeToS_test','S_closeToD_test'};
for k=1:numel(adaptive)
    if ~isfield(S,adaptive{k}), continue; end
    v=S.(adaptive{k});
    rows{end+1,1}=struct('Comparison',string(adaptive{k}),'Test',string(v.test), ...
        'ExperimentalUnit',"session x orientation",'N',v.n,'NNull',NaN, ...
        'Effect',v.mean,'PValue',v.p,'PLow',NaN,'PHigh',NaN); %#ok<AGROW>
end
report=struct('table',table(),'status',"No matching C statistics found", ...
    'note',"Existing source tests: PValue=two-sided; PLow/PHigh=directional sign-flip P. Main C title uses PLow for D/S approach to opposite endpoint.");
if ~isempty(rows), report.table=struct2table(vertcat(rows{:})); report.status="ok"; end
report.nCases=S.nCasesPlot; report.nSessions=S.nSessions;
end
