function tests=test_Figure4
tests=functiontests(localfunctions);
end

function testExplicitPanelDAndPreview(t)
oldPath=path;
restorePath=onCleanup(@()path(oldPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
before=findall(groot,'Type','figure');
closeFigures=onCleanup(@()close_new(before));

source=figure('Visible','off');
b=axes(source);
c=axes(source);
d=axes(source);
e=axes(source);
plot(b,1:3,[0.2 0.4 0.6]);
plot(c,1:3,[-0.4 0 0.4]);
plot(d,1:3,[-1 0 1]);
plot(e,1:3,[5 8 10]);
dReport=table(0.014,'VariableNames',{'RawP'});
d.UserData=struct('statisticsReport',struct('table',dReport));
inputs=struct('B',b,'C',c,'E',e);

[preview,axesPreview,previewStats]=plot_Figure4(inputs,'visible','off','printStats',false);
verifyEqual(t,preview.Tag,'Figure4_BCE');
verifyEmpty(t,axesPreview.D.Children);
verifyEqual(t,previewStats.D.statisticsProvenance,'Unavailable');

inputs.D=d;
[full,axesFull,stats]=plot_Figure4(inputs,'visible','off','printStats',false);
verifyEqual(t,full.Tag,'Figure4');
verifyEqual(t,numel(findall(full,'Type','axes')),6);
verifyEqual(t,axesFull.D.Children.YData,[-1 0 1]);
verifyEqual(t,stats.D.table,dReport);
verifyEqual(t,stats.D.statisticsProvenance,'Supplied axes statisticsReport');
end

function testSignedPanelDUsesTheSourceProjections(t)
oldPath=path;
restorePath=onCleanup(@()path(oldPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
before=findall(groot,'Type','figure');
closeFigures=onCleanup(@()close_new(before));

names={'m1-day1','m1-day1','m2-day1','m2-day1'};
angles={'45','135','45','135'};
for i=1:numel(names)
    base=struct('sessName',names{i},'ori',angles{i},'nRepeatsUsed',10,'zC_op',100);
    on(i)=with_projections(base,2,10,-.6,-.6+.04*i,.2+.01*i); %#ok<AGROW>
    off(i)=with_projections(base,-3,4,-.3,-.3+.03*i,.4-.015*i); %#ok<AGROW>
end
source=struct('onmanifold',struct('session',on),'offmanifold',struct('session',off));
[ax,r]=figure4D(source,'visible','off');
verifyEqual(t,ax.Tag,'Fig4_source_D_signedProjection');
verifyEqual(t,ax.UserData.measure,'signed');
verifyEqual(t,ax.Title.String,'');

i=(1:4)';
expected=[repmat(-.6,4,1),-.6+.04*i,repmat(.4,4,1),.2+.01*i, ...
    repmat(-.3,4,1),-.3+.03*i,repmat(.7,4,1),.4-.015*i];
c=r.signed.caseData;
fields={'OnS','OnSOpto','OnD','OnDOpto','OffS','OffSOpto','OffD','OffDOpto'};
verifyEqual(t,c{:,fields},expected,'AbsTol',1e-12);
points=findall(ax,'Type','scatter','Tag','CnoProj_observations');
[~,order]=sort(arrayfun(@(h)mean(h.XData),points));
y=arrayfun(@(h)h.YData(:),points(order),'UniformOutput',false);
verifyEqual(t,horzcat(y{:}),expected,'AbsTol',1e-12);
verifyEqual(t,numel(findall(ax,'Tag','CnoProj_PValue')),4);
[~,p]=ttest(expected(:,5),expected(:,6));
s=ax.UserData.statisticsReport.pooled;
verifyEqual(t,s.PValue(s.Component=="S" & s.Space=="Off"),p,'AbsTol',1e-12);
verifyTrue(t,isfield(ax.UserData.statisticsReport.relatedMagnitude,'ranova'));
end

function row=with_projections(row,center,span,sNo,sOpto,dOpto)
row.zC_no=center;
row.zS_no=center+sNo*span;
row.zD_no=center+(sNo+1)*span;
row.zS_op=center+sOpto*span;
row.zD_op=center+dOpto*span;
end

function close_new(before)
figures=findall(groot,'Type','figure');
close(figures(~ismember(figures,before)));
end
