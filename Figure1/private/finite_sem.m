function value=finite_sem(x)
x=x(isfinite(x)); value=nan;
if numel(x)>=2, value=std(x)/sqrt(numel(x)); end
end
