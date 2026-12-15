function G=Fig2_fullspace_gain_from_trials(counts,row)
% Full population magnitude on the EXACT ON-manifold evaluation trial draw.
% Matches estimate_gain_modulation_Fullspace conditional on its sampled row:
% pooled-control center; Euclidean single-trial norms; same-angle control mean.
% No fitting, trial selection, RNG draws, opto or off/on scaling.
mu=mean(counts(row.c,:),1);
G=nan(1,4);
for k=1:2
    id=[2 6]; suffix=num2str(id(k));
    c=counts(row.(['c' suffix]),:)-mu;
    s=counts(row.(['s' suffix]),:)-mu;
    d=counts(row.(['d' suffix]),:)-mu;
    reference=mean(sqrt(sum(c.^2,2)));
    if ~isfinite(reference)||reference<=0, continue; end
    G(k)=mean(sqrt(sum(s.^2,2)))/reference;
    G(k+2)=mean(sqrt(sum(d.^2,2)))/reference;
end
end
