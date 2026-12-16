function results = Figure2_fromSessions(basepath,outdir,varargin)
% Build Figure 2 from session files. A shows three time-course views, B shows
% angular shifts, and D shows standard/deviant full-space and on-manifold gains.
% Layout: A (three plots) and B on top; C (blank) and D on the bottom.
% Example (10 is the raw sorted session-list index, not the sample size):
% r=Figure2_fromSessions('/path/to/MMN',[],'exampleSession',10, ...
%   'circularStatsPath','/path/to/circstat');
% figure2D(r);  % Draw D on its own. See also figure2A and figure2B.
% Provide Statistics and Machine Learning Toolbox and CircStat (on the
% MATLAB path or via circularStatsPath). The default data folder is data/
% at the repository root. The default output folder is Figure2_results/.
% A uses the original estimate_stimDim/time-course helpers. B uses the
% original circular decoder (100 repetitions, five folds, seven PCs). D uses
% estimate_gain_modulation_inStimSubspace (10 repetitions), with FULL-space
% norms computed on exactly the same selected trials without extra RNG draws.
% Existing helper normalization and CV scope are preserved; see metadata.
% statisticalUnit='legacy' preserves B session tests and D orientation-session
% tests. 'session' averages D orientations; 'animal' additionally averages
% sessions within each inferred mouse. Plot points follow the selected unit.
% Legacy/session inference does not account for repeated sessions per mouse.
% Raw P and Holm P are exported; pAdjustment='none' preserves old annotations.
% preparedData allows plotting/re-exporting previously computed results with
% fields example, rotationTable, gainTable (see tests/test_Figure2.m).

repo=fileparts(mfilename('fullpath'));
if nargin<1||isempty(basepath), basepath=fullfile(fileparts(repo),'data'); end
if nargin<2||isempty(outdir), outdir=fullfile(repo,'Figure2_results'); end
p=inputParser;
addParameter(p,'exampleSession',10,@(x)(isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x))||ischar(x)||(isstring(x)&&isscalar(x)));
addParameter(p,'minAccuracyIndex',0.125,@(x)isempty(x)||(isscalar(x)&&isfinite(x)));
addParameter(p,'minExampleCells',40,@positive_integer);
addParameter(p,'minCells',50,@positive_integer);
addParameter(p,'nPC',7,@(x)positive_integer(x)&&x>=2&&x<=7);
addParameter(p,'nRotationRepeats',100,@positive_integer);
addParameter(p,'nGainRepeats',10,@positive_integer);
addParameter(p,'nFolds',5,@(x)positive_integer(x)&&x>=2);
addParameter(p,'timeStarts',-0.1:0.05:0.4,@(x)isnumeric(x)&&isvector(x)&&~isempty(x)&&all(isfinite(x))&&all(diff(x)>0));
addParameter(p,'statisticalUnit','legacy',@(x)any(strcmp(x,{'legacy','session','animal'})));
addParameter(p,'pAdjustment','none',@(x)any(strcmp(x,{'none','holm'})));
addParameter(p,'circularStatsPath','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
addParameter(p,'rngSeed',2,@(x)isscalar(x)&&isfinite(x)&&x>=0&&x==fix(x));
addParameter(p,'preparedData',struct(),@(x)isstruct(x)&&isscalar(x));
addParameter(p,'makeFig',true,@logical_scalar);
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'saveFig',true,@logical_scalar);
addParameter(p,'saveResults',true,@logical_scalar);
parse(p,varargin{:}); prm=p.Results;
oldPath=path; pathCleanup=onCleanup(@()path(oldPath));
oldRng=rng; rngCleanup=onCleanup(@()rng(oldRng));
oldFolder=pwd; folderCleanup=onCleanup(@()cd(oldFolder));
addpath(repo,fullfile(repo,'population'),fullfile(repo,'make_data_file'), ...
    fullfile(repo,'decoding','infunction'));
rng(prm.rngSeed,'twister');
if isempty(fieldnames(prm.preparedData))
    circularPath=configure_circular_stats(prm.circularStatsPath);
    data=collect_data(basepath,prm);
else
    data=prm.preparedData; circularPath='Prepared data; no decoder called';
end
validate_data(data);
data.rotationTable.AnimalID=animal_ids(data.rotationTable.Session);
data.gainTable.AnimalID=animal_ids(data.gainTable.Session);
[B,unitB]=summary_units(data.rotationTable,prm.statisticalUnit,false);
[D,unitD]=summary_units(data.gainTable,prm.statisticalUnit,true);
results=struct('params',prm,'basepath',char(basepath),'outdir',char(outdir));
results.params.preparedData=struct(); results.settings=results.params;
results.example=data.example;
results.sourceData.rotation=data.rotationTable;
results.sourceData.gain=data.gainTable;
results.sourceData.trajectories=trajectory_table(data.example);
results.sessionSummary.B=B; results.sessionSummary.D=D;
results.stats.B=rotation_statistics(B,unitB);
results.stats.D=gain_statistics(D,unitD);
% Preserve legacy statistics alongside the selected summaries for review.
results.stats.DOrientationSession=gain_statistics(data.gainTable,'orientation-session');
[animalB,~]=summary_units(data.rotationTable,'animal',false);
[animalD,~]=summary_units(data.gainTable,'animal',true);
results.stats.BAnimal=rotation_statistics(animalB,'animal');
results.stats.DAnimal=gain_statistics(animalD,'animal');
results=add_full_statistics(results,D,unitD,'');
results=add_full_statistics(results,data.gainTable,'orientation-session','OrientationSession');
results=add_full_statistics(results,animalD,'animal','Animal');
results.metadata.conditionNumber=5;
results.metadata.analysisRevision='Figure2D_full_and_on_2026_12_10';
results.metadata.hasFullspace=all(ismember({'FullStandard','FullDeviant'},data.gainTable.Properties.VariableNames));
results.metadata.unitDefinition='Recording-session single units plus multi-units marked isCell; not longitudinal unique neurons';
results.metadata.circularStatsPath=circularPath;
results.metadata.exampleSession=data.example.Session;
results.metadata.exampleListIndex=data.example.SessionListIndex;
results.metadata.nBSessions=numel(unique(data.rotationTable.Session));
results.metadata.nBAnimals=numel(unique(data.rotationTable.AnimalID));
results.metadata.nDSessions=numel(unique(data.gainTable.Session));
results.metadata.nDAnimals=numel(unique(data.gainTable.AnimalID));
results.metadata.animalIDMethod='Session prefix before -day/_day; verify against animal log';
results.metadata.notes={ ...
    'A right: origin-based rays follow the mean stimulus-period PC1/PC2 direction; equal display lengths compare direction, not magnitude. Controls solid, standard dotted, deviant dashed.', ...
    'A: original per-time-bin pooled-trial z-score and control-defined basis preserved.', ...
    'B: original control scaling and basis fitted before fold splitting; held-out controls are not independent of preprocessing.', ...
    'B: angular shift is decoded minus presented angle, wrapped to [-90,90] degrees; averaged-response prediction.', ...
    'D: original helper projects mean-centered raw counts into a basis estimated using standardized controls; not a consistently z-scored magnitude.', ...
    'D FULL: Euclidean single-trial norms in all retained cell dimensions, using the ON evaluation trial draw and its pooled-control center; normalized by same-orientation full control mean norm.', ...
    'D FULL grouped summaries require complete full-space values within each unit, avoiding partial FULL versus all-angle ON averages.', ...
    'D FULL and ON each use their own matched-control magnitude denominator; paired differences compare normalized gains, not absolute vector lengths.', ...
    'B/D original estimators preserved; these normalization/CV issues require separate review before final manuscript claims.', ...
    'Legacy B uses sessions; legacy D uses orientation-session pairs. Neither accounts for all within-mouse dependence.', ...
    'Animal summaries and statistics are also exported. No nonsignificance result establishes equivalence.'};
results.diagnostics=table();
if isfield(data,'diagnostics'), results.diagnostics=data.diagnostics; end
results.fig=[]; results.axes=struct(); results.resultFile='';
if prm.makeFig, [results.fig,results.axes]=plot_Figure2(results); end
if prm.saveResults||(prm.makeFig&&prm.saveFig)
    if ~exist(outdir,'dir'), mkdir(outdir); end
end
if prm.saveResults
    results.resultFile=fullfile(outdir,'Figure2_results.mat');
    fig=results.fig; ax=results.axes; results.fig=[]; results.axes=struct();
    save(results.resultFile,'results','-v7.3'); results.fig=fig; results.axes=ax;
    writetable(simple_columns(results.sourceData.rotation),fullfile(outdir,'Figure2_B_session_shifts_deg.csv'));
    writetable(simple_columns(results.sourceData.gain),fullfile(outdir,'Figure2_D_orientation_session_gains.csv'));
    writetable(results.sourceData.trajectories,fullfile(outdir,'Figure2_A_trajectories.csv'));
    writetable(simple_columns(B),fullfile(outdir,'Figure2_B_display_data.csv'));
    writetable(simple_columns(D),fullfile(outdir,'Figure2_D_display_data.csv'));
    fields=fieldnames(results.stats);
    for i=1:numel(fields)
        writetable(results.stats.(fields{i}),fullfile(outdir,['Figure2_' fields{i} '_statistics.csv']));
    end
    if ~isempty(results.diagnostics), writetable(results.diagnostics,fullfile(outdir,'Figure2_diagnostics.csv')); end
end
if prm.makeFig&&prm.saveFig
    exportgraphics(results.fig,fullfile(outdir,'Figure2.pdf'),'ContentType','vector');
    exportgraphics(results.fig,fullfile(outdir,'Figure2.png'),'Resolution',300);
end
if isfield(results.stats,'DFull')
    fprintf('Figure 2D FULL versus control (one-sample t-tests, plus S-D paired contrast):\n');
    disp(results.stats.DFull(:,{'Comparison','ExperimentalUnit','N','Statistic','DF','RawP','HolmP'}));
    fprintf('Figure 2D FULL versus ON (paired t-tests):\n');
    disp(results.stats.DFullVsOn(:,{'Comparison','ExperimentalUnit','N','Statistic','DF','RawP','HolmP'}));
end
fprintf('Figure 2: example %s; B %d sessions/%d mouse IDs; D %d sessions/%d mouse IDs.\n', ...
    data.example.Session,results.metadata.nBSessions,results.metadata.nBAnimals, ...
    results.metadata.nDSessions,results.metadata.nDAnimals);
end

function data=collect_data(basepath,prm)
experiment=dir(fullfile(basepath,'05*')); experiment=experiment([experiment.isdir]);
if numel(experiment)~=1, error('Fig2:Experiment','Expected exactly one 05* control experiment under %s.',basepath); end
sessions=dir(fullfile(experiment.folder,experiment.name,'*day*')); sessions=sessions([sessions.isdir]);
[~,order]=sort({sessions.name}); sessions=sessions(order);
if isnumeric(prm.exampleSession)
    ie=prm.exampleSession;
    if ie>numel(sessions), error('Fig2:Example','exampleSession=%d but only %d sessions exist.',ie,numel(sessions)); end
else
    ie=find(strcmp({sessions.name},char(prm.exampleSession)),1);
    if isempty(ie), error('Fig2:Example','Requested example session does not exist.'); end
end
rotationRows=cell(0,1); gainRows=cell(0,1); example=struct();
Session=string({sessions.name})'; NCells=nan(numel(sessions),1);
NCellsD=NCells; UsedB=false(numel(sessions),1); UsedD=UsedB; Reason=strings(numel(sessions),1);
for is=1:numel(sessions)
    name=sessions(is).name; folder=fullfile(sessions(is).folder,name);
    try
        [E,spks,keep,counts,index,countsD]=load_session(folder,name,prm);
        NCells(is)=sum(keep); NCellsD(is)=size(countsD,2);
        if is==ie
            if sum(keep)<prm.minExampleCells, error('Fig2:Example','Example has only %d eligible units.',sum(keep)); end
            S=estimate_stimDim(E,counts,1,0,0);
            % The legacy helper expects a final sentinel start whose bin ends
            % after 0.5 s; discard that sentinel from the stored time vector.
            starts=min(prm.timeStarts(prm.timeStarts+0.1<=0.5+1e-12),0.4);
            if isempty(starts), error('Fig2:Example','No complete time bins end by 0.5 s.'); end
            S=compute_stimulus_projection_timecourse(E,spks,keep,S,prm.nPC,[starts(:)' 0.6],0.1);
            example=struct('Session',name,'SessionListIndex',is,'NCells',sum(keep), ...
                'OrientationIndex',index,'TimeStarts',starts(:),'TimeBinWidth',0.1, ...
                'StimulusIDs',S.mean_stimID(:),'MeanProjection',S.mean_stim_proj_time, ...
                'TrialIndex',S.trialindex,'TrialStimulusIDs',S.stimID,'Basis',S.v_stim(:,1:prm.nPC));
        end
        fprintf('Figure 2: %s (%d units)\n',name,sum(keep));
        reasons=strings(0,1);
        try
            if sum(keep)<prm.minCells, error('Fig2:Units','Only %d eligible units; B requires %d.',sum(keep),prm.minCells); end
            values=nan(prm.nRotationRepeats,6);
            for ir=1:prm.nRotationRepeats
                R=decode_orientations_inOutStimSubspace(E,counts,'circular','in',1,prm.nPC,[],prm.nFolds,0,1,1);
                values(ir,:)=[R.control_crossval.shift_mean45 R.control_crossval.shift_mean135 ...
                    R.c2m1_crossval.shift_std_mean R.c2m1_crossval.shift_dev_mean ...
                    R.c2m2_crossval.shift_std_mean R.c2m2_crossval.shift_dev_mean];
                if mod(ir,10)==0, fprintf('  B: repeat %d/%d\n',ir,prm.nRotationRepeats); end
            end
            if any(~isfinite(values(:))), error('Fig2:Rotation','Nonfinite rotation estimates.'); end
            row=table(string(name),sum(keep),index,'VariableNames',{'Session','NCells','OrientationIndex'});
            names={'C45','C135','S135','D45','S45','D135'};
            for j=1:6, row.(names{j})=mean(values(:,j)); end
            row.RepeatShifts={values}; rotationRows{end+1,1}=row; UsedB(is)=true; %#ok<AGROW>
        catch ME
            reasons(end+1)="B: "+string(ME.message); %#ok<AGROW>
        end
        try
            if size(countsD,2)<prm.minCells, error('Fig2:Units','Only %d eligible units; D requires %d.',size(countsD,2),prm.minCells); end
            gains=nan(prm.nGainRepeats,4); fullGains=gains; trialAudit=cell(prm.nGainRepeats,1);
            for ir=1:prm.nGainRepeats
                R=estimate_gain_modulation_inStimSubspace(E,countsD,1,0,0,prm.nPC,0);
                gains(ir,:)=[R.gain_45.std.mean R.gain_135.std.mean R.gain_45.dev.mean R.gain_135.dev.mean];
                trialAudit{ir}=R.trialIndex;
                fullGains(ir,:)=Fig2_fullspace_gain_from_trials(countsD,R.trialIndex);
            end
            if any(~isfinite(gains(:))), error('Fig2:Gain','Nonfinite gain estimates.'); end
            if any(~isfinite(fullGains(:)))
                reasons(end+1)="D full: Nonfinite full-space gain; ON data retained"; %#ok<AGROW>
            end
            row=table(repmat(string(name),2,1),repmat(size(countsD,2),2,1),[45;135], ...
                mean(gains(:,1:2),1)',mean(gains(:,3:4),1)', ...
                'VariableNames',{'Session','NCells','Orientation','Standard','Deviant'});
            row.FullStandard=mean(fullGains(:,1:2),1)';
            row.FullDeviant=mean(fullGains(:,3:4),1)';
            row.RepeatFullGains={fullGains(:,[1 3]);fullGains(:,[2 4])};
            row.RepeatGains={gains(:,[1 3]);gains(:,[2 4])};
            row.TrialAudit={trialAudit;trialAudit}; gainRows{end+1,1}=row; UsedD(is)=true; %#ok<AGROW>
        catch ME
            reasons(end+1)="D: "+string(ME.message); %#ok<AGROW>
        end
        if isempty(reasons), Reason(is)="used"; else, Reason(is)=strjoin(reasons,'; '); end
    catch ME
        Reason(is)=string(ME.message);
    end
end
diagnostics=table(Session,NCells,NCellsD,UsedB,UsedD,Reason);
if isempty(fieldnames(example))
    error('Fig2:Example','Example %s failed: %s. Choose exampleSession explicitly; no substitute was selected.',sessions(ie).name,Reason(ie));
end
if isempty(rotationRows)||isempty(gainRows)
    warning('Fig2:NoGroupData','One or more group panels have no eligible data; see diagnostics.');
end
data.example=example; data.rotationTable=vertcat(rotationRows{:}); data.gainTable=vertcat(gainRows{:});
data.diagnostics=diagnostics;
if isempty(rotationRows), data.rotationTable=empty_rotation(); end
if isempty(gainRows), data.gainTable=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
        'VariableNames',{'Session','NCells','Orientation','Standard','Deviant'});
    data.gainTable.FullStandard=zeros(0,1); data.gainTable.FullDeviant=zeros(0,1);
end
end

function T=empty_rotation()
T=table(strings(0,1),zeros(0,1),'VariableNames',{'Session','NCells'});
for name={'C45','C135','S135','D45','S45','D135'}, T.(name{1})=zeros(0,1); end
end

function [E,spks,keep,counts,index,countsD]=load_session(folder,name,prm)
index=nan;
if ~isempty(prm.minAccuracyIndex)
    A=load(fullfile(folder,'accuracy_orientation.mat'),'full_accuracy','full_accuracy_r');
    index=mean(A.full_accuracy(:))-mean(A.full_accuracy_r(:));
    if ~isfinite(index)||index<prm.minAccuracyIndex, error('Fig2:Accuracy','Orientation index %.4f below threshold.',index); end
end
S=load(fullfile(folder,'eventID.mat'),'eventID'); E=S.eventID;
if istable(E), E=table2struct(E,'ToScalar',true); end
needed={'stim_on','stimID','blockID','blocktype','deviant','opto'};
if ~all(isfield(E,needed)), error('Fig2:Events','Missing event columns.'); end
for i=1:numel(needed), E.(needed{i})=E.(needed{i})(:); end
E.trialNinBlock=zeros(numel(E.stim_on),1);
for block=unique(E.blockID(:))'
    idx=find(E.blockID==block); E.trialNinBlock(idx)=(1:numel(idx))';
end
if isempty(E.stim_on)||any(~isfinite(E.stim_on)), error('Fig2:Events','Invalid stimulus times.'); end
[spks,~,~,~]=extract_spikeinfo(folder,name,1,1);
onset=E.stim_on; counts=zeros(numel(onset),numel(spks.times));
for iu=1:numel(spks.times), counts(:,iu)=count_spikes(spks.times{iu},[onset onset+0.5]); end
% Preserve separate original stationarity definitions: linspace/histc for
% A/B; 300-second edges/histcounts for D. Never force shared unit identities.
edges=linspace(min(onset),max(onset+0.5),(max(onset+0.5)-min(onset))/300);
stationary=true(1,size(counts,2));
for iu=1:numel(spks.times)
    bins=histc(spks.times{iu},edges); %#ok<HISTC>
    stationary(iu)=sum(bins==0)<numel(bins)/5;
end
keep=stationary&mean(counts,1)*2>0.1&spks.isCell(:)'==1;
edgesD=min(onset):300:max(onset+0.5); stationaryD=false(1,size(counts,2));
if numel(edgesD)>=2
    for iu=1:numel(spks.times), stationaryD(iu)=mean(histcounts(spks.times{iu},edgesD)==0)<0.2; end
end
keepD=stationaryD&mean(counts,1)*2>0.1&spks.isCell(:)'==1;
countsD=counts(:,keepD);
counts=counts(:,keep);
end

function counts=count_spikes(times,intervals)
edges=unique(intervals(:)); times=double(times(:)); times=times(times<edges(end));
[~,start]=ismember(intervals(:,1),edges); [~,stop]=ismember(intervals(:,2),edges);
cumulative=[0;cumsum(histcounts(times,edges)')]; counts=cumulative(stop)-cumulative(start);
end

function selected=configure_circular_stats(requested)
selected=char(requested);
if ~isempty(selected)
    if ~isfolder(selected), error('Fig2:CircularStats','Circular Stats folder does not exist: %s.',selected); end
    addpath(selected);
end
if isempty(which('circ_mean'))||isempty(which('circ_corrcc'))
    error('Fig2:CircularStats','Add Circular Statistics Toolbox to your path, or pass circularStatsPath (circ_mean and circ_corrcc are required by the original decoder).');
end
if isempty(selected), selected=fileparts(which('circ_mean')); end
end

function validate_data(data)
if ~all(isfield(data,{'example','rotationTable','gainTable'}))|| ...
        ~istable(data.rotationTable)||~istable(data.gainTable)
    error('Fig2:Data','Data require example, rotationTable and gainTable.');
end
if ~all(ismember({'Session','C45','C135','S135','D45','S45','D135'},data.rotationTable.Properties.VariableNames))|| ...
        ~all(ismember({'Session','Orientation','Standard','Deviant'},data.gainTable.Properties.VariableNames))
    error('Fig2:Data','Missing rotation/gain table columns.');
end
if numel(unique(data.rotationTable.Session))~=height(data.rotationTable)|| ...
        height(unique(data.gainTable(:,{'Session','Orientation'})))~=height(data.gainTable)
    error('Fig2:Data','Rotation rows must be unique per session; gain rows unique per session and orientation.');
end
fullColumns=ismember({'FullStandard','FullDeviant'},data.gainTable.Properties.VariableNames);
if any(fullColumns)&&~all(fullColumns), error('Fig2:Data','Both FullStandard and FullDeviant are required for full-space data.'); end
E=data.example;
if ~all(isfield(E,{'Session','SessionListIndex','StimulusIDs','MeanProjection','TimeStarts','TimeBinWidth'}))|| ...
        size(E.MeanProjection,1)~=numel(E.StimulusIDs)||size(E.MeanProjection,2)<2|| ...
        size(E.MeanProjection,3)~=numel(E.TimeStarts)|| ...
        ~all(ismember([1:8 60 -2],E.StimulusIDs))
    error('Fig2:Data','Example needs all control trajectories, S135 (60), D45 (-2), and matching time bins.');
end
xy=E.MeanProjection(:,1:2,:);
if any(~isfinite(xy(:))), error('Fig2:Data','Example trajectories contain nonfinite values.'); end
end

function ids=animal_ids(sessions)
ids=string(sessions(:));
for i=1:numel(ids)
    token=regexp(char(ids(i)),'(?i)^(.+?)[_-]day','tokens','once');
    if ~isempty(token), ids(i)=string(token{1}); end
end
end

function [T,unit]=summary_units(raw,requested,isGain)
T=raw; unit='session';
if isGain&&strcmp(requested,'legacy'), unit='orientation-session'; return; end
if isGain
    names={'Standard','Deviant'};
    if all(ismember({'FullStandard','FullDeviant'},raw.Properties.VariableNames))
        names=[names {'FullStandard','FullDeviant'}];
    end
else
    names={'C45','C135','S135','D45','S45','D135'};
end
if strcmp(requested,'animal'), unit='animal'; end
% Average orientations per session before averaging sessions per mouse.
if isGain, T=group_mean(T,'Session',names); T.AnimalID=animal_ids(T.Session); end
if strcmp(requested,'animal'), T=group_mean(T,'AnimalID',names); end
end

function T=group_mean(raw,key,names)
ids=unique(string(raw.(key)),'stable'); T=table(ids,'VariableNames',{key});
for j=1:numel(names)
    T.(names{j})=nan(numel(ids),1);
    for i=1:numel(ids)
        values=raw.(names{j})(string(raw.(key))==ids(i));
        if startsWith(names{j},'Full')
            % Avoid pairing a partial FULL average with an all-angle ON mean.
            T.(names{j})(i)=mean(values);
        else
            T.(names{j})(i)=mean(values,'omitnan');
        end
    end
end
% Retain mouse and session counts for statistics, also for animal summaries.
T.NSourceSessions=zeros(height(T),1); T.NSourceAnimals=zeros(height(T),1);
for i=1:numel(ids)
    idx=string(raw.(key))==ids(i);
    if ismember('Session',raw.Properties.VariableNames), T.NSourceSessions(i)=numel(unique(raw.Session(idx))); end
    if ismember('AnimalID',raw.Properties.VariableNames), T.NSourceAnimals(i)=numel(unique(raw.AnimalID(idx))); end
end
end

function S=rotation_statistics(T,unit)
names={'C45','C135','S135','D45','S45','D135'};
pairs=[2 3;1 4;1 5;2 6;3 5;3 4;5 6];
S=table();
for i=1:size(pairs,1)
    a=names{pairs(i,1)}; b=names{pairs(i,2)};
    row=contrast(T,T.(b)-T.(a),[b ' - ' a],unit,'deg','Two-sided paired t-test');
    S=[S;row]; %#ok<AGROW>
end
% Eighth original comparison pools the two oddball types within sessions.
% Preserve it for audit; its nesting is described by ExperimentalUnit.
row=contrast([T;T],[T.S135-T.D45;T.S45-T.D135],'Pooled standard - deviant', ...
    [unit '-blocktype'],'deg','Two-sided paired t-test');
if ismember('NSourceSessions',T.Properties.VariableNames)&&~ismember('Session',T.Properties.VariableNames)
    valid=isfinite(T.S135-T.D45)|isfinite(T.S45-T.D135);
    row.NSessions=sum(T.NSourceSessions(valid));
end
S=[S;row]; S.HolmP=holm(S.RawP);
S.CorrectionFamily=repmat("B: eight original rotation contrasts",height(S),1);
end

function S=gain_statistics(T,unit,space)
if nargin<3, space='on-manifold'; end
S=[contrast(T,T.Standard-1,'Standard - control',unit,'ratio','Two-sided one-sample t-test'); ...
   contrast(T,T.Deviant-1,'Deviant - control',unit,'ratio','Two-sided one-sample t-test')];
S.HolmP=holm(S.RawP); S.CorrectionFamily=repmat("D: two "+string(space)+" versus-control tests",2,1);
row=contrast(T,T.Standard-T.Deviant,'Standard - deviant',unit,'ratio','Two-sided paired t-test');
row.HolmP=row.RawP;
if strcmp(space,'on-manifold'), row.CorrectionFamily="D: direct standard-deviant contrast";
else, row.CorrectionFamily="D: "+string(space)+" direct standard-deviant contrast"; end
S=[S;row];
end

function results=add_full_statistics(results,T,unit,suffix)
if ~all(ismember({'FullStandard','FullDeviant'},T.Properties.VariableNames)), return; end
F=T; F.Standard=T.FullStandard; F.Deviant=T.FullDeviant;
results.stats.(['DFull' suffix])=gain_statistics(F,unit,'full-space');
S=[contrast(T,T.FullStandard-T.Standard,'Standard full - on-manifold',unit,'ratio','Two-sided paired t-test'); ...
    contrast(T,T.FullDeviant-T.Deviant,'Deviant full - on-manifold',unit,'ratio','Two-sided paired t-test')];
S.HolmP=holm(S.RawP);
S.CorrectionFamily=repmat("D: two full versus on-manifold contrasts",2,1);
results.stats.(['DFullVsOn' suffix])=S;
end

function S=contrast(T,d,label,unit,effectUnits,testName)
valid=isfinite(d); d=d(valid); n=numel(d); mu=mean(d); sd=std(d);
stat=nan; pv=nan; lo=nan; hi=nan; dz=nan;
if n>=2
    [~,pv,ci,st]=ttest(d); stat=st.tstat; lo=ci(1); hi=ci(2); dz=mu/sd;
end
ns=nan; na=nan;
if ismember('Session',T.Properties.VariableNames), ns=numel(unique(T.Session(valid)));
elseif ismember('NSourceSessions',T.Properties.VariableNames), ns=sum(T.NSourceSessions(valid)); end
if ismember('AnimalID',T.Properties.VariableNames), na=numel(unique(T.AnimalID(valid))); end
S=table(string(label),string(unit),n,ns,na,string(testName),"two-sided", ...
    stat,max(n-1,0),mu,string(effectUnits),lo,hi,dz,pv, ...
    'VariableNames',{'Comparison','ExperimentalUnit','N','NSessions','NAnimals','Test','Sidedness', ...
    'Statistic','DF','EffectEstimate','EffectUnits','CI95Lower','CI95Upper','CohensDz','RawP'});
S.CIMethod=repmat("Pointwise Student t interval; not adjusted for clustering or multiplicity",height(S),1);
end

function adjusted=holm(p)
adjusted=nan(size(p)); valid=find(isfinite(p)); [v,order]=sort(p(valid));
if ~isempty(v), adjusted(valid(order))=min(1,cummax((numel(v):-1:1)'.*v)); end
end

function T=trajectory_table(E)
Session=strings(0,1); StimulusID=[]; TimeStart=[]; TimeEnd=[]; PC1=[]; PC2=[];
for i=1:numel(E.StimulusIDs)
    n=numel(E.TimeStarts); Session=[Session;repmat(string(E.Session),n,1)]; %#ok<AGROW>
    StimulusID=[StimulusID;repmat(E.StimulusIDs(i),n,1)]; %#ok<AGROW>
    TimeStart=[TimeStart;E.TimeStarts(:)]; TimeEnd=[TimeEnd;E.TimeStarts(:)+E.TimeBinWidth]; %#ok<AGROW>
    PC1=[PC1;reshape(E.MeanProjection(i,1,:),[],1)]; PC2=[PC2;reshape(E.MeanProjection(i,2,:),[],1)]; %#ok<AGROW>
end
T=table(Session,StimulusID,TimeStart,TimeEnd,PC1,PC2);
end

function T=simple_columns(T)
names={'RepeatShifts','RepeatGains','RepeatFullGains','TrialAudit'};
T(:,intersect(names,T.Properties.VariableNames))=[];
end

function tf=positive_integer(x)
tf=isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x);
end

function tf=logical_scalar(x)
tf=islogical(x)&&isscalar(x);
end
