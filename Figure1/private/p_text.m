function text=p_text(p)
if ~isfinite(p), text='n/a'; else, text=sprintf('%.3g',p); end
end
