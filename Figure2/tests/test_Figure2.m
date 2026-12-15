function tests=test_Figure2
tests=functiontests(localfunctions);
end

function setupOnce(t)
t.TestData.path=path; addpath(fileparts(fileparts(mfilename('fullpath'))));
end

function teardownOnce(t)
path(t.TestData.path);
end

function testSeparatePanelCohortsAndLegacyStatistics(t)
data=fixture(); before=rng; beforePath=path; beforeFolder=pwd;
r=run_prepared(data);
verifyEqual(t,rng,before); verifyEqual(t,path,beforePath); verifyEqual(t,pwd,beforeFolder);
verifyEqual(t,r.metadata.nBSessions,3); verifyEqual(t,r.metadata.nDSessions,2);
verifyEqual(t,r.metadata.nBAnimals,2); verifyEqual(t,r.metadata.nDAnimals,1);
verifyEqual(t,height(r.stats.B),8); verifyEqual(t,r.stats.B.N, [3*ones(7,1);6]);
verifyEqual(t,r.stats.D.N,4*ones(3,1));
verifyEqual(t,r.stats.D.ExperimentalUnit,repmat("orientation-session",3,1));
verifyEqual(t,r.stats.DFull.N,4*ones(3,1));
verifyEqual(t,r.stats.DFullVsOn.N,4*ones(2,1));
[~,pf]=ttest(data.gainTable.FullStandard,1);
[~,pp]=ttest(data.gainTable.FullStandard,data.gainTable.Standard);
verifyEqual(t,r.stats.DFull.RawP(1),pf,'AbsTol',1e-12);
verifyEqual(t,r.stats.DFullVsOn.RawP(1),pp,'AbsTol',1e-12);
[~,p,ci,st]=ttest(data.gainTable.Standard,1);
verifyEqual(t,r.stats.D.RawP(1),p,'AbsTol',1e-12);
verifyEqual(t,r.stats.D.Statistic(1),st.tstat,'AbsTol',1e-12);
verifyEqual(t,r.stats.D.CI95Lower(1),ci(1)-1,'AbsTol',1e-12);
verifyEqual(t,r.stats.D.CI95Upper(1),ci(2)-1,'AbsTol',1e-12);
verifyGreaterThanOrEqual(t,r.stats.D.HolmP(1:2),r.stats.D.RawP(1:2));
end

function testSessionThenAnimalAggregation(t)
data=fixture(); r=run_prepared(data,'statisticalUnit','session');
verifyEqual(t,r.sessionSummary.D.Standard,[0.75;0.85],'AbsTol',1e-12);
verifyEqual(t,r.stats.D.N,2*ones(3,1));
verifyEqual(t,r.sessionSummary.D.FullStandard,[.89;1.02],'AbsTol',1e-12);
verifyEqual(t,r.stats.DFullVsOn.N,2*ones(2,1));
r=run_prepared(data,'statisticalUnit','animal');
verifyEqual(t,height(r.sessionSummary.B),2);
verifyEqual(t,r.sessionSummary.D.Standard,0.8,'AbsTol',1e-12);
verifyEqual(t,r.stats.D.N,ones(3,1)); verifyTrue(t,all(isnan(r.stats.D.RawP)));
verifyEqual(t,r.stats.B.NSessions(1),3);
end

function testLayoutAndExports(t)
data=fixture(); out=tempname; cleanup=onCleanup(@()rmdir(out,'s'));
before=findall(groot,'Type','figure'); cleanupFig=onCleanup(@()close_new(before));
r=run_prepared(data,'makeFig',true,'saveResults',true,'outdir',out);
verifyEqual(t,numel(r.axes.A),3); verifyEqual(t,numel(r.axes.D),2);
verifyEqual(t,numel(findobj(r.fig,'Type','axes')),7);
verifyEmpty(t,get(r.axes.C,'Children'));
verifyTrue(t,isfile(r.resultFile));
verifyTrue(t,isfile(fullfile(out,'Figure2_A_trajectories.csv')));
verifyTrue(t,isfile(fullfile(out,'Figure2_D_statistics.csv')));
verifyTrue(t,isfile(fullfile(out,'Figure2_DFull_statistics.csv')));
verifyTrue(t,isfile(fullfile(out,'Figure2_DFullVsOn_statistics.csv')));
for j=1:2
    verifyEqual(t,r.axes.D(j).XTick,[1 2]);
    verifyEqual(t,r.axes.D(j).XTickLabel,{'Full';'On-manifold'});
    verifyEqual(t,numel(findall(r.axes.D(j),'Type','scatter')),2);
    verifyEqual(t,numel(findall(r.axes.D(j),'Tag','Fig2_D_full_vs_control')),1);
    verifyEqual(t,numel(findall(r.axes.D(j),'Tag','Fig2_D_full_vs_on')),1);
    verifyEqual(t,findall(r.axes.D(j),'Tag','Fig2_D_full_vs_control').String, ...
        ['P = ' sprintf('%.3g',r.stats.DFull.RawP(j))]);
    verifyEqual(t,findall(r.axes.D(j),'Tag','Fig2_D_full_vs_on').String, ...
        ['Full vs ON: P = ' sprintf('%.3g',r.stats.DFullVsOn.RawP(j))]);
end
saved=load(r.resultFile,'results'); verifyEmpty(t,saved.results.fig);

% Exercise the directory entry point with prepared data and reuse its
% results for the other standalone panels.
[a,panelResults]=figure2A(out,[],'preparedData',data,'visible','off');
b=figure2B(panelResults);
d=figure2D(panelResults);
verifyEqual(t,{a.Tag,b.Tag,d.Tag},{'Fig2_A1','Fig2_A2','Fig2_A3','Fig2_B','Fig2_D1','Fig2_D2'});
verifyEqual(t,numel(findall(ancestor(a(1),'figure'),'Type','axes')),3);
verifyEqual(t,numel(findall(ancestor(b,'figure'),'Type','axes')),1);
verifyEqual(t,numel(findall(ancestor(d(1),'figure'),'Type','axes')),2);
verifyEqual(t,numel(findall(a(3),'Tag','Fig2_direction_ray')),4);
verifyEqual(t,d(1).XTickLabel,r.axes.D(1).XTickLabel);
end

function testBadExampleIsRejected(t)
data=fixture(); data.example.TimeStarts=0;
verifyError(t,@()run_prepared(data),'Fig2:Data');
end

function testFullNormsUseExactRowsAndNoRandomDraws(t)
X=[0 0;2 0;0 2;2 2;3 1;1 3;4 2;2 4;1 1;3 3];
row=struct('c',(1:4)','c2',[1;2],'c6',[3;4], ...
    's2',[5;9],'s6',[6;9],'d2',[7;10],'d6',[8;10]);
state=rng; G=Fig2_fullspace_gain_from_trials(X,row); verifyEqual(t,rng,state);
reference=sqrt(2);
expected=[1 1 (sqrt(10)+sqrt(8))/2 (sqrt(10)+sqrt(8))/2]/reference;
verifyEqual(t,G,expected,'AbsTol',1e-12);
Z=Fig2_fullspace_gain_from_trials(ones(size(X)),row); verifyTrue(t,all(isnan(Z)));
end

function testOldDataCannotInventFullSpaceAndOnStatsStayIdentical(t)
data=fixture(); r=run_prepared(data);
data.gainTable(:,{'FullStandard','FullDeviant'})=[]; old=run_prepared(data);
verifyFalse(t,isfield(old.stats,'DFull'));
verifyEqual(t,old.stats.D,r.stats.D); verifyEqual(t,old.stats.B,r.stats.B);
verifyEqual(t,old.sessionSummary.D.Standard,r.sessionSummary.D.Standard);
end

function testIncompleteFullDoesNotChangeOnCohortOrPairPartialMeans(t)
data=fixture(); data.gainTable.FullStandard(1)=NaN;
r=run_prepared(data,'statisticalUnit','session');
verifyEqual(t,r.stats.D.N,2*ones(3,1));
verifyEqual(t,r.stats.DFull.N(1),1); verifyEqual(t,r.stats.DFullVsOn.N(1),1);
verifyTrue(t,isnan(r.sessionSummary.D.FullStandard(1)));
verifyEqual(t,r.stats.DFull.N(2),2);
end

function r=run_prepared(data,varargin)
out=tempdir;
cfg=struct('preparedData',data,'makeFig',false,'visible','off','saveFig',false,'saveResults',false);
for i=1:2:numel(varargin)
    if strcmp(varargin{i},'outdir'), out=varargin{i+1}; else, cfg.(varargin{i})=varargin{i+1}; end
end
names=fieldnames(cfg); args=cell(1,2*numel(names));
for i=1:numel(names), args{2*i-1}=names{i}; args{2*i}=cfg.(names{i}); end
r=Figure2_fromSessions('',out,args{:});
end

function data=fixture()
Session=["wt1-day1";"wt1-day2";"wt2-day1"];
C45=[0.1;0.2;0.4]; C135=[-0.2;-0.1;-0.3];
S135=[-8;-7;-9]; D45=[8;6;7]; S45=[9;7;8]; D135=[-7;-5;-8];
data.rotationTable=table(Session,C45,C135,S135,D45,S45,D135);
Session=repelem(Session(1:2),2); Orientation=repmat([45;135],2,1);
Standard=[0.7;0.8;0.8;0.9]; Deviant=[1.1;1.2;1.2;1.3];
data.gainTable=table(Session,Orientation,Standard,Deviant);
data.gainTable.FullStandard=Standard+[.12;.16;.14;.20];
data.gainTable.FullDeviant=Deviant+[.20;.10;.15;.25];
% Include nested audit cells to verify that CSV exports omit complex fields.
data.gainTable.TrialAudit=repmat({{struct('c2',[1;2])}},4,1);
ids=[1:8 60 -2]; starts=(-0.1:0.05:0.4)'; xyz=zeros(10,7,numel(starts));
for i=1:10
    angle=i*pi/5; if i==9, angle=6*pi/5+0.2; elseif i==10, angle=2*pi/5+0.2; end
    xyz(i,1,:)=cos(angle)*(0.5+(1:numel(starts))/10);
    xyz(i,2,:)=sin(angle)*(0.5+(1:numel(starts))/10);
end
data.example=struct('Session','wt1-day1','SessionListIndex',10, ...
    'StimulusIDs',ids(:),'MeanProjection',xyz,'TimeStarts',starts,'TimeBinWidth',0.1);
end

function close_new(before)
f=findall(groot,'Type','figure'); close(f(~ismember(f,before)));
end
