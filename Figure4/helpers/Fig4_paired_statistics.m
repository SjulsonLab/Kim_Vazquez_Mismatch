function T=Fig4_paired_statistics(labels,left,right,units)
% Capture the same two-sided paired t-tests already used by B/E sources.
% No resampling, new contrasts, correction or biological aggregation.
rows=cell(numel(labels),1);
for k=1:numel(labels)
    a=left{k}(:); b=right{k}(:);
    if numel(a)~=numel(b), error('Fig4Stats:Pairing','Unequal paired lengths for %s.',labels{k}); end
    [~,p,ci,st]=ttest(a,b); good=~isnan(a-b); d=a(good)-b(good);
    rows{k}=struct('Comparison',string(labels{k}),'NPairs',sum(good), ...
        'MeanA',mean(a(good)),'MeanB',mean(b(good)),'EffectAMinusB',mean(d), ...
        't',st.tstat,'df',st.df,'PValue',p,'CI95Low',ci(1),'CI95High',ci(2), ...
        'Test',"Two-sided paired t-test",'ExperimentalUnit',string(units{k}), ...
        'Correction',"None; original source convention");
end
T=struct2table(vertcat(rows{:}));
end
