function ps=selected_p(S,adjustment)
if strcmp(adjustment,'holm'), ps=S.HolmP; else, ps=S.RawP; end
end
