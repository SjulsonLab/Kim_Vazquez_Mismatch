function dot_mean(a,x,v,c)
v=v(isfinite(v)); n=numel(v);
if n==0, return; end
if n==1, offset=0; else, offset=linspace(-0.09,0.09,n)'; end
scatter(a,x+offset,v,30,c,'filled','MarkerFaceAlpha',0.55);
mu=mean(v); se=std(v)/sqrt(n); if n<2, se=nan; end
errorbar(a,x,mu,se,'k','LineWidth',1.4,'CapSize',7);
plot(a,x,mu,'ko','MarkerFaceColor','k','MarkerSize',4);
end
