function tests=test_Figure3
tests=functiontests(localfunctions);
end

function testPanelMapping(t)
originalPath=path;
cleanupPath=onCleanup(@()path(originalPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
before=findall(groot,'Type','figure');
cleanupFigures=onCleanup(@()close_new(before));

r.parameters.visible='off';
r.summary.sessName={'session-one','session-two'};
r.summary.fig3B=zeros(2,3,4);
r.summary.fig3B(:,1,:)=-reshape(1:8,2,1,4)/10;
r.summary.fig3B(:,3,:)=reshape(1:8,2,1,4)/10;
r.summary.fig3D.values=reshape(0.51:0.01:0.62,2,3,2);
pairNames={'pair_D45_S45','pair_D135_S135','pair_D45_S135','pair_D135_S45'};
for i=1:4
    r.summary.(pairNames{i}).S_below_C.p_low=0.001*i;
    r.summary.(pairNames{i}).D_above_C.p_high=0.002*i;
end
for ori={'ori45','ori135'}
    for space={'full','on_manifold','off_manifold'}
        r.summary.fig3D.(ori{1}).(space{1}).aboveChance.p_high=0.05;
    end
end

[fig,ax]=plot_Figure3(r);
verifyEqual(t,{ax.B.Tag,ax.C.Tag},{'Fig3_B','Fig3_C'});
verifyEqual(t,numel(findall(fig,'Type','axes')),2);
verifyEqual(t,ax.B.Position(3),ax.C.Position(3));
expectedB=sort(100*r.summary.fig3D.values(:));
expectedC=sort(reshape(r.summary.fig3B(:,[1 3],:),[],1));
verifyEqual(t,scatter_values(ax.B),expectedB,'AbsTol',1e-12);
verifyEqual(t,scatter_values(ax.C),expectedC,'AbsTol',1e-12);

b=figure3B(r);
c=figure3C(r);
verifyEqual(t,scatter_values(b),expectedB,'AbsTol',1e-12);
verifyEqual(t,scatter_values(c),expectedC,'AbsTol',1e-12);
bFig=ancestor(b,'figure');
cFig=ancestor(c,'figure');
verifyEqual(t,bFig.Tag,'Figure3B');
verifyEqual(t,cFig.Tag,'Figure3C');
end

function values=scatter_values(ax)
points=findall(ax,'Type','scatter');
y=arrayfun(@(point)point.YData(:),points,'UniformOutput',false);
values=sort(vertcat(y{:}));
end

function close_new(before)
figures=findall(groot,'Type','figure');
close(figures(~ismember(figures,before)));
end
