function tests=test_Figure1
tests=functiontests(localfunctions);
end

function setupOnce(testCase)
repo=fileparts(fileparts(mfilename('fullpath')));
testCase.TestData.path=path;
addpath(repo,fullfile(repo,'decoding'));
end

function teardownOnce(testCase)
path(testCase.TestData.path);
end

function testSessionMeansAndFiveDecoderConditions(testCase)
[U,S]=fixture();
before=rng; beforePath=path; beforeFolder=pwd;
r=prepared(U,S);
verifyEqual(testCase,rng,before);
verifyEqual(testCase,path,beforePath);
verifyEqual(testCase,pwd,beforeFolder);
verifyEqual(testCase,height(r.sessionSummary),2);
% First average orientations within a cell, then cells within the session.
verifyEqual(testCase,r.sessionSummary.MeanS,[2;6],'AbsTol',1e-12);
verifyEqual(testCase,r.sessionSummary.MeanC,[3;7],'AbsTol',1e-12);
verifyEqual(testCase,r.sessionSummary.MeanD,[4;8],'AbsTol',1e-12);
verifyEqual(testCase,r.sessionSummary.NCells,[2;4]);
% Distinct orientation/repeat values ensure these are session averages.
expected=[0.15;0.25];
verifyEqual(testCase,r.decoderSummary.IndexAggregate,expected,'AbsTol',1e-12);
verifyEqual(testCase,r.decoderSummary.IndexFull,expected+0.02,'AbsTol',1e-12);
verifyEqual(testCase,r.decoderSummary.IndexPositive,expected+0.04,'AbsTol',1e-12);
verifyEqual(testCase,r.decoderSummary.IndexNegative,expected+0.06,'AbsTol',1e-12);
verifyEqual(testCase,r.decoderSummary.IndexMixed,expected+0.08,'AbsTol',1e-12);
verifyEqual(testCase,height(r.stats.D),3);
verifyEqual(testCase,height(r.stats.FvsShuffle),5);
verifyEqual(testCase,height(r.stats.Fpairwise),10);
verifyEqual(testCase,r.stats.FvsShuffle.nSessions,2*ones(5,1));
end

function testMissingDecoderConditionIsRejected(testCase)
[U,S]=fixture(); S=rmfield(S,'Full_accuracy_mixed');
verifyError(testCase,@()prepared(U,S),'Fig1:DecoderData');
end

function testCohortAndMetadata(testCase)
[U,S]=fixture();
extra=U(1:2,:); extra.Session(:)="extra-day1";
U=[U;extra];
r=prepared(U,S,'animalSex','male');
% A valid FR-only session must survive the default analysis-specific rules.
verifyEqual(testCase,height(r.sessionSummary),3);
verifyEqual(testCase,height(r.decoderSummary),2);
verifyTrue(testCase,ismember("extra-day1",r.sessionSummary.Session));
verifyEmpty(testCase,r.metadata.cohort.FRExcluded);
verifyEqual(testCase,height(r.unitTable),8);
verifyEqual(testCase,r.metadata.cohort.nAnimals,2);
verifyEqual(testCase,r.metadata.cohort.nFRAnimals,2);
verifyEqual(testCase,r.metadata.cohort.nDecoderAnimals,1);
verifyEqual(testCase,r.metadata.animalSex,'male');
% Shared sessions remain an explicit optional comparison.
r=prepared(U,S,'matchPanelSessions',true);
verifyEqual(testCase,r.sessionSummary.Session,["wt1-day1";"wt1-day2"]);
verifyEqual(testCase,r.metadata.cohort.FRExcluded,"extra-day1");
verifyEqual(testCase,height(r.unitTable),6);
verifyEqual(testCase,r.metadata.cohort.nAnimals,1);
verifyEqual(testCase,r.sessionSummary.AnimalID,["wt1";"wt1"]);
% Explicit order must be applied consistently to both summaries and the two
% orientation rows for each decoder session.
ordered=prepared(U,S,'sessionNames',{'wt1-day2','wt1-day1'});
verifyEqual(testCase,ordered.sessionSummary.Session,["wt1-day2";"wt1-day1"]);
verifyEqual(testCase,ordered.decoderSummary.IndexAggregate,[0.25;0.15],'AbsTol',1e-12);
verifyEqual(testCase,ordered.decoderData.Full_accuracy_all(1:2,:),S.Full_accuracy_all(3:4,:));
verifyError(testCase,@()prepared(U,S,'sessionNames',{'missing-day1'}),'Fig1:CohortMissing');
end

function testSavedCacheMustMatchAnalysisSettings(testCase)
[U,S]=fixture();
outdir=tempname; mkdir(outdir); cleanup=onCleanup(@()rmdir(outdir,'s'));
cache=fullfile(outdir,'cached.mat');
% Full metadata are deliberately not required for prepared decoderData, but
% an on-disk result must record matching analysis settings.
save(cache,'-struct','S');
verifyError(testCase,@()Figure1_fromSessions('',outdir, ...
    'unitTable',U,'decoderFile',cache,'makeFig',false,'saveFig',false,'saveResults',false), ...
    'Fig1:DecoderSettings');
end

function testSaveAndPanelLayout(testCase)
[U,S]=fixture();
% Include a zero DD effect to test the third polarity slice.
U.FR_d2(1)=U.FR_c2(1); U.FR_d6(1)=U.FR_c6(1);
outdir=tempname; cleanupDir=onCleanup(@()rmdir(outdir,'s'));
original=findall(groot,'Type','figure'); cleanupFig=onCleanup(@()close_new_figures(original));
r=prepared(U,S,'makeFig',true,'saveResults',true,'outdir',outdir);
verifyEqual(testCase,r.resultFile,fullfile(outdir,'Figure1_results.mat'));
verifyTrue(testCase,isfile(r.resultFile));
verifyTrue(testCase,isfile(fullfile(outdir,'Figure1_session_FR.csv')));
saved=load(r.resultFile,'results');
verifyEmpty(testCase,saved.results.fig);
verifyEmpty(testCase,fieldnames(saved.results.axes));
for name={'A','B','C','D','F'}
    verifyEqual(testCase,numel(findobj(r.fig,'Type','axes','Tag',['Fig1_' name{1}])),1);
end
verifyEmpty(testCase,get(r.axes.A,'Children'));
verifyEqual(testCase,numel(r.axes.E),3);
verifyEqual(testCase,numel(findobj(r.fig,'Tag','Fig1_F_p')),5);
verifyEqual(testCase,numel(findobj(r.fig,'Tag','Fig1_D_p')),3);
verifyGreaterThan(testCase,r.axes.B.Position(2),r.axes.D.Position(2));
verifyGreaterThan(testCase,r.axes.C.Position(2),r.axes.F.Position(2));
verifyEqual(testCase,numel(findobj(r.fig,'Type','axes')),8);
% DD has positive and zero cases, with matching slice colors.
patches=findobj(r.axes.E(1),'Type','patch');
verifyEqual(testCase,numel(patches),2);
faceColors=vertcat(patches.FaceColor);
verifyTrue(testCase,ismember([0.5 0.9 0.5],faceColors,'rows'));
verifyTrue(testCase,ismember([0.65 0.65 0.65],faceColors,'rows'));

originalVisibility=get(groot,'DefaultFigureVisible');
cleanupVisibility=onCleanup(@()set(groot,'DefaultFigureVisible',originalVisibility));
set(groot,'DefaultFigureVisible','off');
individual=[figure1B(),figure1C(r.resultFile),figure1D(r),figure1E(r),figure1F(r)];
verifyEqual(testCase,{individual.Tag}, ...
    {'Fig1_B','Fig1_C','Fig1_D','Fig1_E1','Fig1_E2','Fig1_E3','Fig1_F'});
verifyEqual(testCase,individual(2).Title.String,r.axes.C.Title.String);
verifyEqual(testCase,numel(findobj(individual(3),'Tag','Fig1_D_p')),3);
verifyEqual(testCase,numel(findobj(individual(7),'Tag','Fig1_F_p')),5);
end

function testNestedMasksMatchingAndAggregateCancellation(testCase)
y=[zeros(12,1);ones(12,1)];
X=[repmat([ones(1,6) 3*ones(1,6)],12,1);repmat([3*ones(1,6) ones(1,6)],12,1)];
rng(7);
[a,b]=decode_mmn_twoOri_nested(X,y,X,y,0.5,3,3,0.025,false,2,true,false, ...
    @centroid_predict,@(truth,prediction)mean(truth==prediction),false);
verifyEqual(testCase,a.aggregate,0.5*ones(1,3));
for result={a,b}
    r=result{1};
    verifyEqual(testCase,r.all,ones(1,3));
    verifyEqual(testCase,r.pos,ones(1,3));
    verifyEqual(testCase,r.neg,ones(1,3));
    verifyEqual(testCase,r.mixed,ones(1,3));
    verifyEqual(testCase,r.n.pos,6*ones(1,3));
    verifyEqual(testCase,r.n.neg,r.n.pos);
    verifyEqual(testCase,r.n.mixed,r.n.pos);
    for f=1:3
        audit=r.audit{f};
        verifyEqual(testCase,numel(audit.mixedPositiveUnits),3);
        verifyEqual(testCase,numel(audit.mixedNegativeUnits),3);
        verifyEmpty(testCase,intersect(audit.trainRows,audit.testRows));
    end
end
end

function testSelectionUsesBothOrientationsTrainingTrialsOnly(testCase)
y=[zeros(12,1);ones(12,1)];
X=[repmat([ones(1,6) 3*ones(1,6)],12,1);repmat([3*ones(1,6) ones(1,6)],12,1)];
other=X; X(1,1)=1000;
rng(8);
[a,b]=decode_mmn_twoOri_nested(X,y,other,y,0.5,3,1,0.025,false,2,true,false, ...
    @centroid_predict,@(truth,prediction)mean(truth==prediction),false);
for f=1:3
    trA=a.audit{f}.trainRows; trB=b.audit{f}.trainRows;
    deltaA=mean(X(trA(y(trA)==1),:),1)-mean(X(trA(y(trA)==0),:),1);
    deltaB=mean(other(trB(y(trB)==1),:),1)-mean(other(trB(y(trB)==0),:),1);
    expected=find(mean([deltaA;deltaB],1)>0);
    verifyEqual(testCase,a.audit{f}.positivePool,expected);
    verifyEqual(testCase,b.audit{f}.positivePool,expected);
end
heldOutFold=cellfun(@(fold)ismember(1,fold.testRows),a.audit);
verifyTrue(testCase,ismember(1,a.audit{heldOutFold}.positivePool));
end

function testRawFiringRatesAndWindowBoundary(testCase)
[~,S]=fixture();
basepath=tempname; folder=fullfile(basepath,'05control','wt1-day1'); mkdir(folder);
cleanup=onCleanup(@()rmdir(basepath,'s'));
write_raw_session(folder,[2 3 4;4 3 2],2);
r=Figure1_fromSessions(basepath,tempdir,'decoderData',S,'minAccuracyIndex',[], ...
    'makeFig',false,'saveFig',false,'saveResults',false);
verifyEqual(testCase,r.unitTable.FR_s2,[4;8],'AbsTol',1e-12);
verifyEqual(testCase,r.unitTable.FR_c2,[6;6],'AbsTol',1e-12);
verifyEqual(testCase,r.unitTable.FR_d2,[8;4],'AbsTol',1e-12);
verifyEqual(testCase,r.sessionSummary{:,{'MeanS','MeanC','MeanD'}},[6 6 6],'AbsTol',1e-12);
verifyEqual(testCase,r.stats.D.nSessions,ones(3,1));
verifyTrue(testCase,all(isnan(r.stats.D.pValue))); % A single session cannot supply a group test.
verifyTrue(testCase,r.diagnostics.FR.Used);

original=findall(groot,'Type','figure'); cleanupFig=onCleanup(@()close_new_figures(original));
originalVisibility=get(groot,'DefaultFigureVisible');
cleanupVisibility=onCleanup(@()set(groot,'DefaultFigureVisible',originalVisibility));
set(groot,'DefaultFigureVisible','off');
[axC,fromC]=figure1C(basepath);
[axD,fromD]=figure1D(basepath);
[axE,fromE]=figure1E(basepath);
verifyEqual(testCase,{axC.Tag,axD.Tag,axE.Tag},{'Fig1_C','Fig1_D','Fig1_E1','Fig1_E2','Fig1_E3'});
verifyEqual(testCase,fromC.unitTable,r.unitTable);
verifyEqual(testCase,fromD.sessionSummary,r.sessionSummary);
verifyTrue(testCase,isequaln(fromD.stats.D,r.stats.D));
verifyEqual(testCase,fromE.unitTable,r.unitTable);
verifyFalse(testCase,isfield(fromC,'decoderData'));
end

function testRawDecoderWithoutFiringRateAnalysis(testCase)
basepath=tempname; folder=fullfile(basepath,'05control','wt1-day1'); mkdir(folder);
cleanup=onCleanup(@()rmdir(basepath,'s'));
write_raw_session(folder,[2 3 5;2 3 5;4 3 2;4 3 2],4);
fig=figure('Visible','off'); cleanupFig=onCleanup(@()close(fig));
opts={'nrep',1,'nFolds',2,'nShuffle',2,'minN',2};
stimFile=fullfile(folder,'stim_v2.mat');
unusedForF=fullfile(basepath,'stim_v2.mat');
movefile(stimFile,unusedForF);
[~,fromF]=figure1F(basepath,axes('Parent',fig),'minCells',4,'decoderOptions',opts);
verifyEqual(testCase,fromF.decoderSource,'fresh nested decoding');
verifyFalse(testCase,isfield(fromF,'unitTable'));
verifyEqual(testCase,fromF.decoderSummary.Session,"wt1-day1");
actual={'ActualAggregate','ActualFull','ActualPositive','ActualNegative','ActualMixed'};
verifyEqual(testCase,fromF.decoderSummary{:,actual},ones(1,5));

movefile(unusedForF,stimFile);
combined=Figure1_fromSessions(basepath,[],'recomputeDecoder',true, ...
    'minCells',4,'decoderOptions',opts,'makeFig',false,'saveResults',false);
verifyTrue(testCase,isequaln(fromF.decoderData,combined.decoderData));
verifyEqual(testCase,fromF.decoderSummary,combined.decoderSummary);
verifyTrue(testCase,isequaln(fromF.stats.FvsShuffle,combined.stats.FvsShuffle));
end

function write_raw_session(folder,counts,repeats)
blockOnset=(0:100:800)'; blockOffset=blockOnset+99;
save(fullfile(folder,'stim_v2.mat'),'blockOnset','blockOffset');
full_accuracy=0.9; full_accuracy_r=0.5;
save(fullfile(folder,'accuracy_orientation.mat'),'full_accuracy','full_accuracy_r');
E=struct('stim_on',[],'stimID',[],'deviant',[],'opto',[], ...
    'blocktype',[],'blockID',[],'standard_rep',[]);
nUnits=size(counts,1);
times=cell(nUnits,1); trial=0;
for ori=[2 6]
    for opto=0:1
        for condition=1:3 % S, C, D
            for rep=1:repeats
                trial=trial+1; onset=220+2*trial;
                E.stim_on(trial,1)=onset; E.stimID(trial,1)=ori;
                E.deviant(trial,1)=condition==3; E.opto(trial,1)=opto;
                E.blocktype(trial,1)=condition~=2; E.blockID(trial,1)=3+(condition~=2);
                E.standard_rep(trial,1)=2;
                for unit=1:nUnits
                    % The spike at onset+0.5 must be excluded from [start,end).
                    times{unit}=[times{unit};onset+linspace(0,0.4,counts(unit,condition))';onset+0.5];
                end
            end
        end
    end
end
eventID=E; save(fullfile(folder,'eventID_v1.mat'),'eventID');
ch=struct('spk',(2:nUnits+1)','mua',6); save(fullfile(folder,'cellLayer_v2.mat'),'ch');
spikes=struct('times',{times},'ts',{times},'UID',1:nUnits,'cluID',1:nUnits,'iscell',ones(nUnits,1));
CellClass=struct('pE',ones(1,nUnits),'blockset',ones(nUnits,3));
save(fullfile(folder,'wt1-day1.spikes.cellinfo.mat'),'spikes');
save(fullfile(folder,'wt1-day1.CellClass.cellinfo.mat'),'CellClass');
mua=struct('times',{{[]}},'ts',{{[]}},'UID',1,'cluID',nUnits+1,'iscell',0);
muaClass=struct('pE',1,'blockset',ones(1,3));
save(fullfile(folder,'wt1-day1.mua.cellinfo.mat'),'mua');
save(fullfile(folder,'wt1-day1.muaClass.cellinfo.mat'),'muaClass');
end

function prediction=centroid_predict(X,y,test)
% Assert training-only normalization in every actual/shuffled fold.
assert(all(abs(mean(X,1))<1e-10));
mu0=mean(X(y==0,:),1); mu1=mean(X(y==1,:),1);
prediction=double(sum((test-mu1).^2,2)<sum((test-mu0).^2,2));
end

function r=prepared(U,S,varargin)
outdir=tempdir;
cfg=struct('unitTable',U,'decoderData',S,'makeFig',false,'visible','off','saveFig',false,'saveResults',false);
for i=1:2:numel(varargin)
    if strcmp(varargin{i},'outdir'), outdir=varargin{i+1};
    else, cfg.(varargin{i})=varargin{i+1}; end
end
names=fieldnames(cfg); args=cell(1,2*numel(names));
for i=1:numel(names), args{2*i-1}=names{i}; args{2*i}=cfg.(names{i}); end
r=Figure1_fromSessions('',outdir,args{:});
end

function [U,S]=fixture()
Session=[repmat("wt1-day1",2,1);repmat("wt1-day2",4,1)];
UnitIndex=[1;2;1;2;3;4];
FR_s2=[0;2;2;4;6;8]; FR_s6=FR_s2+2;
FR_c2=FR_s2+1; FR_c6=FR_s6+1;
FR_d2=FR_s2+2; FR_d6=FR_s6+2;
U=table(Session,UnitIndex,FR_s2,FR_c2,FR_d2,FR_s6,FR_c6,FR_d6);
S.Session_name={'wt1-day1';'wt1-day2'};
names={'aggregate','all','pos','neg','mixed'};
for i=1:5
    S.(['Full_accuracy_' names{i}])=[0.60 0.64;0.66 0.70;0.70 0.74;0.76 0.80]+0.02*(i-1);
    S.(['Accuracy_r_' names{i}])=0.5*ones(4,2);
end
end

function close_new_figures(original)
current=findall(groot,'Type','figure'); close(current(~ismember(current,original)));
end
