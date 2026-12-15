function [m,e]=mean_and_error(x)
x=x(isfinite(x));
if isempty(x), m=nan; e=nan; return; end
m=mean(x);
if numel(x)<2, e=nan; else, e=std(x)/sqrt(numel(x)); end
end
