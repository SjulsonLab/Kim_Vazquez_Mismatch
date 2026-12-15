function offset=jitter(n,width)
if n==1, offset=0; else, offset=linspace(-width,width,n)'; end
end
