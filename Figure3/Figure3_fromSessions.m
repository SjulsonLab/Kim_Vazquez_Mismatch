function results = Figure3_fromSessions(basepath,outdir,varargin)
% Build Figure 3. B shows context decoding and C shows signed off-manifold
% projections from the same cross-validation run. Use processed MMN session
% MAT files and MATLAB with Statistics and Machine Learning Toolbox.
%
% results = Figure3_fromSessions('/path/to/MMN');
% figure3B(results);   % Draw B on its own. See also figure3C.
%
% Defaults use control condition 05, five repeats of five folds, seed 3, and
% 1,000,000 sign flips. The fit of the control stimulus manifold precedes
% the fold split. The D-S axis, sign and scale are fitted to training trials
% only, and the plotted projections use held-out S, C and D trials.
% Sign-flip tests use recording sessions as the observations.
%
% The default input folder is data/ at the repository root. MAT, PDF and PNG
% exports go to Figure3_results/ by default. Set makeFig=false to compute
% results without making plots, or saveResults=false to skip the MAT export.

repo = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(basepath), basepath = fullfile(fileparts(repo),'data'); end
if nargin < 2 || isempty(outdir), outdir = fullfile(repo,'Figure3_results'); end

p = inputParser;
addParameter(p,'timewin',[0 0.5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'condition_number',5,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'index_threshold',0.125,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'minCells',50,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'minTrialsPerCond',3,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'useMedianTrials',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'isnumcontrolled',1,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'isOneVectorOut',0,@(x)isnumeric(x)&&isscalar(x)&&ismember(x,[0 1]));
addParameter(p,'nPC',7,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'nRepeats',5,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'nFolds',5,@(x)isnumeric(x)&&isscalar(x)&&ismember(x,[2 5]));
addParameter(p,'nNull',1000000,@(x)isnumeric(x)&&isscalar(x)&&x>=100);
addParameter(p,'rngSeed',3,@(x)isnumeric(x)&&isscalar(x));
% Optional mouse labels correspond to sorted session folders.
addParameter(p,'mouseIDs',{},@(x)iscellstr(x)||isstring(x));
addParameter(p,'makeFig',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'saveFig',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveResults',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'visible','on',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});
prm = p.Results;
oldPath = path;
pathCleanup = onCleanup(@()path(oldPath));
oldRng = rng;
rngCleanup = onCleanup(@()rng(oldRng));
addpath(fullfile(repo,'helpers'));
rng(prm.rngSeed,'twister');

%% Find sessions
if prm.condition_number == 5
    experiment = dir(fullfile(basepath,'05*'));
elseif prm.condition_number == 15
    experiment = dir(fullfile(basepath,'15*'));
else
    error('Unknown condition_number=%d.',prm.condition_number);
end
experiment = experiment([experiment.isdir]);
experiment = experiment(~ismember({experiment.name},{'.','..'}));
if isempty(experiment)
    error('No experiment folder found under %s.',basepath);
end
if numel(experiment)>1
    warning('Multiple experiment folders found. Using %s.',experiment(1).name);
end

expPath = fullfile(basepath,experiment(1).name);
sessionlist = dir(fullfile(expPath,'*day*'));
sessionlist = sessionlist([sessionlist.isdir]);
sessionlist = sessionlist(~ismember({sessionlist.name},{'.','..'}));
if isempty(sessionlist)
    sessionlist = dir(expPath);
    sessionlist = sessionlist([sessionlist.isdir]);
    sessionlist = sessionlist(~ismember({sessionlist.name},{'.','..'}));
end
sessList = cellfun(@(x)fullfile(expPath,x),{sessionlist.name}, ...
    'UniformOutput',false);
sessList = sort(sessList(:));
if isempty(sessList)
    error('No sessions found in %s.',expPath);
end
fprintf('Found %d sessions in %s\n',numel(sessList),expPath);
if ~isempty(prm.mouseIDs) && numel(prm.mouseIDs) ~= numel(sessList)
    error('mouseIDs must have one entry per sorted session folder.');
end

%% Analyze all repeats
sessionRep = struct([]);
for iRep = 1:prm.nRepeats
    fprintf('\n================ Repeat %d/%d ================\n',iRep,prm.nRepeats);
    for iSess = 1:numel(sessList)
        sessPath = sessList{iSess};
        [~,sessName] = fileparts(sessPath);
        fprintf('[%d/%d] %s\n',iSess,numel(sessList),sessName);
        try
            dat = GET_SESSION_TRIAL_MATRICES(sessPath,prm.timewin, ...
                'condition_number',prm.condition_number, ...
                'index_threshold',prm.index_threshold, ...
                'minCells',prm.minCells);
            condArray = extract_condition_matrices_from_dat(dat);
            [eventID,cell_spikes] = load_population_for_manifold(sessPath,prm);
            if size(cell_spikes,2) ~= dat.nCells
                error(['Cell count mismatch: GET_SESSION_TRIAL_MATRICES returned %d ' ...
                    'cells, but manifold loading returned %d.'], ...
                    dat.nCells,size(cell_spikes,2));
            end
            stimulusDim = fit_stimulus_manifold(eventID,cell_spikes,prm);
            condArray = normalize_condArray(condArray,stimulusDim,prm.isOneVectorOut);
            nPC_used = min(prm.nPC,size(stimulusDim.v_stim,2));
            Vstim = stimulusDim.v_stim(:,1:nPC_used);
            foldOut = analyze_one_session(condArray,Vstim,prm);
            decoding = decode_context_within_orientation(condArray,Vstim,prm);
            for iFold = 1:numel(foldOut)
                out = foldOut(iFold);
                out.decoding = decoding;
                out.nPC_used = nPC_used;
                out.stimulusRank = size(stimulusDim.v_stim,2);
                out.sessPath = sessPath;
                out.sessName = sessName;
                if ~isempty(prm.mouseIDs)
                    out.mouseID = char(prm.mouseIDs(iSess));
                else
                    out.mouseID = '';
                end
                out.repeatIndex = iRep;
                sessionRep = append_struct_safe(sessionRep,out);
            end
        catch ME
            warning('Skipping %s: %s',sessName,ME.message);
        end
    end
end
if isempty(sessionRep)
    error('No valid sessions were available.');
end

session = average_repeats(sessionRep);
results = struct('parameters',prm,'experimentPath',expPath,'session',session, ...
    'session_rep',sessionRep,'summary',summarize_sessions(session,prm), ...
    'fig',[],'axes',struct(),'resultFile','');

if prm.saveResults
    if ~isfolder(outdir), mkdir(outdir); end
    results.resultFile = fullfile(outdir,sprintf( ...
        'Figure3_results_fold%d_rep%d_null%d.mat',prm.nFolds,prm.nRepeats,prm.nNull));
    save(results.resultFile,'results','-v7.3');
    fprintf('Saved results: %s\n',results.resultFile);
end
if prm.makeFig
    [results.fig,results.axes] = plot_Figure3(results,'saveFig',logical(prm.saveFig),'outdir',outdir);
end
end

%% ========================================================================
function out = analyze_one_session(condArray,Vstim,prm)
[cond45,cond135] = get_orientation_conditions(condArray);

ntr = [size(cond45.S_no,2),size(cond45.C_no,2),size(cond45.D_no,2), ...
       size(cond135.S_no,2),size(cond135.C_no,2),size(cond135.D_no,2)];
if any(ntr < prm.nFolds)
    error('Each no-opto condition needs at least nFolds=%d trials.',prm.nFolds);
end

fS45=make_kfold_indices(ntr(1),prm.nFolds); fC45=make_kfold_indices(ntr(2),prm.nFolds);
fD45=make_kfold_indices(ntr(3),prm.nFolds); fS135=make_kfold_indices(ntr(4),prm.nFolds);
fC135=make_kfold_indices(ntr(5),prm.nFolds); fD135=make_kfold_indices(ntr(6),prm.nFolds);

out=struct([]);
for iFold=1:prm.nFolds
    [S45tr,S45te]=select_fold(cond45.S_no,fS45,iFold); [C45tr,C45te]=select_fold(cond45.C_no,fC45,iFold);
    [D45tr,D45te]=select_fold(cond45.D_no,fD45,iFold); [S135tr,S135te]=select_fold(cond135.S_no,fS135,iFold);
    [C135tr,C135te]=select_fold(cond135.C_no,fC135,iFold); [D135tr,D135te]=select_fold(cond135.D_no,fD135,iFold);
    muS45tr=trial_average(S45tr,prm.useMedianTrials); muS45te=trial_average(S45te,prm.useMedianTrials);
    muC45tr=trial_average(C45tr,prm.useMedianTrials); muC45te=trial_average(C45te,prm.useMedianTrials);
    muD45tr=trial_average(D45tr,prm.useMedianTrials); muD45te=trial_average(D45te,prm.useMedianTrials);
    muS135tr=trial_average(S135tr,prm.useMedianTrials); muS135te=trial_average(S135te,prm.useMedianTrials);
    muC135tr=trial_average(C135tr,prm.useMedianTrials); muC135te=trial_average(C135te,prm.useMedianTrials);
    muD135tr=trial_average(D135tr,prm.useMedianTrials); muD135te=trial_average(D135te,prm.useMedianTrials);
    CsharedTr=mean([muC45tr,muC135tr],2,'omitnan'); CsharedTe=mean([muC45te,muC135te],2,'omitnan');
    o=struct(); o.Vstim=Vstim; o.Cshared=CsharedTe; o.muC45=muC45te; o.muC135=muC135te;
    o.pair_D45_S45=analyze_pair_cv(muS45tr,muD45tr,muC45tr,muS45te,muD45te,muC45te,Vstim,'S45','D45','D45-S45');
    o.pair_D135_S135=analyze_pair_cv(muS135tr,muD135tr,muC135tr,muS135te,muD135te,muC135te,Vstim,'S135','D135','D135-S135');
    o.pair_D45_S135=analyze_pair_cv(muS135tr,muD45tr,CsharedTr,muS135te,muD45te,CsharedTe,Vstim,'S135','D45','D45-S135');
    o.pair_D135_S45=analyze_pair_cv(muS45tr,muD135tr,CsharedTr,muS45te,muD135te,CsharedTe,Vstim,'S45','D135','D135-S45');
    % Transfer the fixed source-orientation axis, sign, and training scale
    % to HELD-OUT trials of the other orientation. Target standard/deviant
    % trials never contribute to fitting this axis or its scale. Control
    % trials from both orientations do define the shared stimulus manifold.
    o.transfer_45_to_135=project_heldout_on_source_axis( ...
        o.pair_D45_S45,muS135te,muC135te,muD135te);
    o.transfer_135_to_45=project_heldout_on_source_axis( ...
        o.pair_D135_S135,muS45te,muC45te,muD45te);
    o.nTrials=struct('S45',ntr(1),'C45',ntr(2),'D45',ntr(3),'S135',ntr(4),'C135',ntr(5),'D135',ntr(6));
    o.foldIndex=iFold; out=append_struct_safe(out,o);
end
end

function pair = analyze_pair_cv(muStr,muDtr,CrefTr,muSte,muDte,CrefTe,Vstim,sLabel,dLabel,axisLabel)
vDS = muDtr-muStr;
vDS_off = vDS-Vstim*(Vstim'*vDS);
if norm(vDS_off)<eps
    error('%s off-manifold D-S component has near-zero norm.',axisLabel);
end
U = vDS_off/norm(vDS_off);

zStr = U'*(muStr-CrefTr);
zDtr = U'*(muDtr-CrefTr);
if zDtr<zStr
    U = -U;
    zStr = -zStr;
    zDtr = -zDtr;
end
span = zDtr-zStr;
if span<eps
    error('%s projected D-S span has near-zero magnitude.',axisLabel);
end

pair = struct();
pair.axisLabel = axisLabel;
pair.sLabel = sLabel;
pair.dLabel = dLabel;
pair.U = U;
pair.Cref = CrefTe;
pair.Cref_train = CrefTr;
pair.zS_train = zStr;
pair.zD_train = zDtr;
zS = U'*(muSte-CrefTe);
zD = U'*(muDte-CrefTe);
pair.zS = zS;
pair.zD = zD;
pair.zS_norm = zS/span;
pair.zD_norm = zD/span;
pair.span = span;
pair.opposite = pair.zS_norm*pair.zD_norm<0;
pair.oppositionIndex = -4*pair.zS_norm*pair.zD_norm;
pair.fracDS_offManifold = norm(vDS_off)^2/max(norm(vDS)^2,eps);
end

function transfer = project_heldout_on_source_axis(source,muS,muC,muD)
% Reuse exactly the source-trained off-manifold D-S axis and its scale.
% Subtract only the HELD-OUT target control mean to establish its zero;
% no target S/D information is used to align or normalize the axis.
transfer = struct();
transfer.U = source.U;
transfer.span = source.span;
transfer.Cref = muC;
transfer.zS = source.U'*(muS-muC);
transfer.zD = source.U'*(muD-muC);
transfer.zS_norm = transfer.zS/source.span;
transfer.zD_norm = transfer.zD/source.span;
transfer.opposite = transfer.zS_norm < 0 && transfer.zD_norm > 0;
end

function decoding = decode_context_within_orientation(condArray,Vstim,prm)
% S vs D at a FIXED physical orientation. Use only no-opto trials;
% folds are made separately for each class. Control-trained Vstim is fixed
% before this CV, as in the rest of the script. Training and test S/D
% examples are disjoint; no D-S axis is fitted to the testing trials.
% S and D of the same orientation occur in different oddball blocks;
% this decoder therefore measures condition information, including any
% block/history effects, and cannot by itself establish expectation.
[c45,c135] = get_orientation_conditions(condArray);
conds = {c45,c135};
decoding = struct();
spaceNames = {'full','on','off'};
for iOri = 1:2
    o = conds{iOri};
    S = o.S_no'; D = o.D_no'; % trials x cells
    if min(size(S,1),size(D,1)) < prm.nFolds
        error('Insufficient standard/deviant trials for %d-fold decoding.',prm.nFolds);
    end
    S_on = (Vstim*(Vstim'*S'))';
    D_on = (Vstim*(Vstim'*D'))';
    XS = {S,S_on,S-S_on};
    XD = {D,D_on,D-D_on};
    fS = make_kfold_indices(size(S,1),prm.nFolds);
    fD = make_kfold_indices(size(D,1),prm.nFolds);
    scores = nan(prm.nFolds,3);
    for iFold = 1:prm.nFolds
        for iSpace = 1:3
            [sTr,sTe] = select_fold(XS{iSpace}',fS,iFold);
            [dTr,dTe] = select_fold(XD{iSpace}',fD,iFold);
            sTr=sTr'; sTe=sTe'; dTr=dTr'; dTe=dTe';
            % Independently equalize the two classes within each split.
            nTrain = min(size(sTr,1),size(dTr,1));
            nTest  = min(size(sTe,1),size(dTe,1));
            sTr=sTr(randperm(size(sTr,1),nTrain),:);
            dTr=dTr(randperm(size(dTr,1),nTrain),:);
            sTe=sTe(randperm(size(sTe,1),nTest),:);
            dTe=dTe(randperm(size(dTe,1),nTest),:);
            if nTrain < 2 || nTest < 1
                error('Not enough trials per class in a decoder fold.');
            end
            model = fitcsvm([sTr;dTr], ...
                [zeros(nTrain,1);ones(nTrain,1)], ...
                'KernelFunction','linear','Standardize',false, ...
                'BoxConstraint',1);
            pred = predict(model,[sTe;dTe]);
            scores(iFold,iSpace) = (mean(pred(1:nTest)==0) + ...
                mean(pred(nTest+1:end)==1))/2;
        end
    end
    key = sprintf('ori%s',o.ori);
    decoding.(key).foldAccuracy = scores;
    decoding.(key).accuracy = mean(scores,1,'omitnan');
    decoding.(key).spaceNames = spaceNames;
    decoding.(key).nStandard = size(S,1);
    decoding.(key).nDeviant = size(D,1);
end
end

function foldID=make_kfold_indices(n,nFolds)
order=randperm(n); foldID=zeros(1,n);
foldID(order)=mod(0:n-1,nFolds)+1;
end

function [Xtrain,Xtest]=select_fold(X,foldID,iFold)
Xtrain=X(:,foldID~=iFold); Xtest=X(:,foldID==iFold);
end

%% ========================================================================
function sessionAvg = average_repeats(sessionAll)
sessNames = {sessionAll.sessName};
uSess = unique(sessNames,'stable');
sessionAvg = struct([]);
pairNames = {'pair_D45_S45','pair_D135_S135','pair_D45_S135','pair_D135_S45'};
scalarFields = {'zS','zD','zS_norm','zD_norm','span','opposite', ...
    'oppositionIndex','fracDS_offManifold'};

for iSess = 1:numel(uSess)
    idx = strcmp(sessNames,uSess{iSess});
    ss = sessionAll(idx);
    sOut = ss(1);
    sOut.repeatIndex = [];
    sOut.foldIndex = [];
    sOut.nRepeatsUsed = numel(unique([ss.repeatIndex]));
    sOut.nCVFitsUsed = numel(ss);
    for ip = 1:numel(pairNames)
        pn = pairNames{ip};
        pOut = ss(1).(pn);
        for iF = 1:numel(scalarFields)
            f = scalarFields{iF};
            vals = arrayfun(@(x)x.(pn).(f),ss);
            pOut.(f) = mean(vals,'omitnan');
            pOut.([f '_stdAcrossCVFits']) = std(vals,'omitnan');
        end
        pOut.opposite = mean(arrayfun(@(x)x.(pn).opposite,ss))>=0.5;
        sOut.(pn) = pOut;
    end
    transfers = {'transfer_45_to_135','transfer_135_to_45'};
    for ip = 1:2
        pn = transfers{ip};
        pOut = ss(1).(pn);
        fields = {'zS','zD','zS_norm','zD_norm','span'};
        for iF = 1:numel(fields)
            f = fields{iF};
            vals = arrayfun(@(x)x.(pn).(f),ss);
            pOut.(f) = mean(vals,'omitnan');
        end
        % Record the fraction across CV folds, not a new inference unit.
        pOut.fractionOppositeCV = mean(arrayfun(@(x)x.(pn).opposite,ss));
        sOut.(pn) = pOut;
    end
    % Decoding was run once per repeat, then copied to its CV fold records.
    % Average only one copy per repeat so folds are never treated as sessions.
    decReps = ss([ss.foldIndex]==1);
    for ori = {'ori45','ori135'}
        key = ori{1};
        accCells = arrayfun(@(x)x.decoding.(key).accuracy, ...
            decReps,'UniformOutput',false);
        allAcc = vertcat(accCells{:});
        sOut.decoding.(key).accuracy = mean(allAcc,1,'omitnan');
        sOut.decoding.(key).repeatAccuracy = allAcc;
        sOut.decoding.(key).spaceNames = {'full','on','off'};
    end
    sessionAvg = append_struct_safe(sessionAvg,sOut);
end
end

%% ========================================================================
function summary = summarize_sessions(session,prm)
% Retain the legacy numeric summary field names for saved-result compatibility.
% summary.fig3B supplies panel C, and summary.fig3D supplies panel B.
pairNames = {'pair_D45_S45','pair_D135_S135','pair_D45_S135','pair_D135_S45'};
nSess = numel(session);
summary = struct();
summary.nSessions = nSess;
summary.sessName = {session.sessName}';
summary.mouseID = {session.mouseID}';

Y = nan(nSess,3,4); % session x [standard control deviant] x comparison
for ip = 1:4
    pn = pairNames{ip};
    s = arrayfun(@(x)x.(pn).zS_norm,session)';
    d = arrayfun(@(x)x.(pn).zD_norm,session)';
    Y(:,1,ip) = s;
    Y(:,2,ip) = 0; % held-out matched control is the reference
    Y(:,3,ip) = d;
    v = struct();
    v.S_minus_C = s;
    v.D_minus_C = d;
    v.S_below_C = one_sample_signflip_null(s,prm.nNull);
    v.D_above_C = one_sample_signflip_null(d,prm.nNull);
    % WARNING: the D-S axis was selected from training D-S differences;
    % D-S separation is partly built into axis selection. Emphasize
    % held-out signed control-referenced positions instead.
    summary.(pn) = v;
end
summary.fig3B = Y;
summary.fig3C = [mean(Y(:,1,1:2),3,'omitnan'), ...
                 mean(Y(:,3,1:2),3,'omitnan')];
summary.fig3C_S_below_C = one_sample_signflip_null(summary.fig3C(:,1),prm.nNull);
summary.fig3C_D_above_C = one_sample_signflip_null(summary.fig3C(:,2),prm.nNull);

% Supplementary diagnostic: transfer one fixed source-trained axis to a
% different, held-out orientation. All tests treat sessions as units.
names = {'pair_D45_S45','transfer_45_to_135', ...
         'pair_D135_S135','transfer_135_to_45'};
T = nan(nSess,3,4);
summary.transfer = struct();
for ip = 1:4
    s = arrayfun(@(x)x.(names{ip}).zS_norm,session)';
    d = arrayfun(@(x)x.(names{ip}).zD_norm,session)';
    T(:,1,ip) = s;
    T(:,2,ip) = 0; % target held-out control is centered at zero
    T(:,3,ip) = d;
    summary.transfer.(names{ip}).S_minus_C = s;
    summary.transfer.(names{ip}).D_minus_C = d;
    summary.transfer.(names{ip}).S_below_C = one_sample_signflip_null(s,prm.nNull);
    summary.transfer.(names{ip}).D_above_C = one_sample_signflip_null(d,prm.nNull);
end
summary.transfer.values = T;

% Main panel B: linear S/D decoding at the SAME physical orientation.
% Accuracy is balanced by class and compared with 50% chance across sessions.
spaceNames = {'Full','On-manifold','Off-manifold'};
oriNames = {'ori45','ori135'};
scoreByOri = nan(nSess,3,2);
summary.fig3D = struct();
for iOri = 1:2
    key = oriNames{iOri};
    accCells = arrayfun(@(x)x.decoding.(key).accuracy, ...
        session,'UniformOutput',false);
    scoreByOri(:,:,iOri) = vertcat(accCells{:});
    for iSpace = 1:3
        sp = lower(spaceNames{iSpace});
        sp = strrep(sp,'-','_');
        summary.fig3D.(key).(sp).accuracy = scoreByOri(:,iSpace,iOri);
        summary.fig3D.(key).(sp).aboveChance = ...
            one_sample_signflip_null(scoreByOri(:,iSpace,iOri)-.5,prm.nNull);
    end
    summary.fig3D.(key).offMinusOn = one_sample_signflip_null( ...
        scoreByOri(:,3,iOri)-scoreByOri(:,2,iOri),prm.nNull);
end
summary.fig3D.values = scoreByOri;
end

%% ========================================================================
function stimulusDim = fit_stimulus_manifold(eventID,cell_spikes,prm)
stimulusDim = estimate_stimDim_v1(eventID,cell_spikes, ...
    prm.isnumcontrolled,prm.isOneVectorOut,0);
required = {'v_stim','controlMean','controlSD','manifoldCenter','invalidNeuron'};
if ~all(isfield(stimulusDim,required))
    error(['Stimulus-manifold function must return v_stim, controlMean, ' ...
        'controlSD, manifoldCenter, and invalidNeuron.']);
end
end

function condArray = normalize_condArray(condArray,stimulusDim,isOneVectorOut)
% Apply exactly the transform fitted using the no-opto control trials.
fields = {'S_no','C_no','D_no','S_op','C_op','D_op'};
for k = 1:numel(condArray)
    for iF = 1:numel(fields)
        f = fields{iF};
        X = condArray(k).(f)'; % trials x cells
        X = (X-stimulusDim.controlMean)./stimulusDim.controlSD;
        X(:,stimulusDim.invalidNeuron) = 0;
        if isOneVectorOut
            X = X-mean(X,2,'omitnan');
        end
        X = X-stimulusDim.manifoldCenter;
        condArray(k).(f) = X'; % cells x trials
    end
end
end

function [eventID,cell_spikes] = load_population_for_manifold(sessPath,prm)
% Reconstruct the same valid-unit population used by the session extractor.
[~,basename] = fileparts(sessPath);
eventFile = fullfile(sessPath,'eventID.mat');
if ~exist(eventFile,'file'), error('Missing %s.',eventFile); end
E = load(eventFile);
if ~isfield(E,'eventID'), error('%s does not contain eventID.',eventFile); end
eventID = E.eventID;

if ~isfield(eventID,'trialNinBlock')
    eventID.trialNinBlock = zeros(size(eventID.blockID));
    for ib = unique(eventID.blockID(:))'
        idx = eventID.blockID == ib;
        eventID.trialNinBlock(idx) = (1:sum(idx))';
    end
end

[spks,~,~,~] = extract_spikeinfo(sessPath,basename,1,1);
stim_on = eventID.stim_on;
intervals = [stim_on+prm.timewin(1),stim_on+prm.timewin(2)];
temp_cs = cell2mat(cellfun(@(x)histc(x,sort(intervals(:))), ...
    spks.times,'UniformOutput',false));
cell_spikes_all = temp_cs(1:2:end,:);

duration = diff(prm.timewin);
fr = mean(cell_spikes_all,1,'omitnan')'/duration;
ini_t = min(stim_on);
fin_t = max(stim_on+prm.timewin(2));
edges5 = ini_t:300:fin_t;
if numel(edges5) < 5
    edges5 = linspace(ini_t,fin_t,10);
end
bin5 = cell2mat(cellfun(@(x)histc(x,edges5), ...
    spks.times,'UniformOutput',false));
cells2keep = ~(sum(bin5==0,1) >= size(bin5,1)/5)' & ...
    fr>0.1 & spks.isCell(:)==1;
cell_spikes = cell_spikes_all(:,cells2keep);

if size(cell_spikes,2) < prm.minCells
    error('Only %d valid cells; minCells=%d.',size(cell_spikes,2),prm.minCells);
end
end

function [cond45,cond135] = get_orientation_conditions(condArray)
cond45=[]; cond135=[];
for k=1:numel(condArray)
    if strcmp(condArray(k).ori,'45'), cond45=condArray(k); end
    if strcmp(condArray(k).ori,'135'), cond135=condArray(k); end
end
if isempty(cond45)||isempty(cond135)
    error('Both 45 and 135 conditions are required.');
end
end

function condArray = extract_condition_matrices_from_dat(dat)
requiredFields = {'S45_no','C45_no','D45_no','S45_op','C45_op','D45_op', ...
    'S135_no','C135_no','D135_no','S135_op','C135_op','D135_op'};
for i=1:numel(requiredFields)
    if ~isfield(dat,requiredFields{i})
        error('Missing required dat field: %s',requiredFields{i});
    end
end
if ~isfield(dat,'nCells'), error('dat.nCells is required.'); end
oris = {'45','135'};
condArray = struct([]);
for k=1:numel(oris)
    o = oris{k};
    condArray(k).ori = o;
    condArray(k).S_no = ensure_cells_by_trials(dat.(['S' o '_no']),dat.nCells);
    condArray(k).C_no = ensure_cells_by_trials(dat.(['C' o '_no']),dat.nCells);
    condArray(k).D_no = ensure_cells_by_trials(dat.(['D' o '_no']),dat.nCells);
    condArray(k).S_op = ensure_cells_by_trials(dat.(['S' o '_op']),dat.nCells);
    condArray(k).C_op = ensure_cells_by_trials(dat.(['C' o '_op']),dat.nCells);
    condArray(k).D_op = ensure_cells_by_trials(dat.(['D' o '_op']),dat.nCells);
end
end

function X = ensure_cells_by_trials(X,nCells)
if isempty(X), error('Encountered empty trial matrix.'); end
if size(X,1)==nCells
    return;
elseif size(X,2)==nCells
    X=X';
else
    error('Matrix size [%d x %d] does not match nCells=%d.', ...
        size(X,1),size(X,2),nCells);
end
end

function mu = trial_average(X,useMedianTrials)
if useMedianTrials
    mu = median(X,2,'omitnan');
else
    mu = mean(X,2,'omitnan');
end
mu = mu(:);
end

function out = one_sample_signflip_null(x,nNull)
x=x(:); x=x(isfinite(x));
out=struct('test','one-sample sign-flip null','n',numel(x),'nNull',nNull);
if isempty(x)
    out.obsMean=NaN; out.nullMean=nan(nNull,1); out.p_high=NaN;
    out.p_low=NaN; out.p_two=NaN; out.nullCI95=[NaN NaN]; return;
end
obs=mean(x,'omitnan'); n=numel(x); nullMean=nan(nNull,1);
for i=1:nNull
    flip=2*(rand(n,1)>0.5)-1;
    nullMean(i)=mean(x.*flip,'omitnan');
end
out.obsMean=obs; out.nullMean=nullMean;
out.p_high=(sum(nullMean>=obs)+1)/(nNull+1);
out.p_low=(sum(nullMean<=obs)+1)/(nNull+1);
out.p_two=(sum(abs(nullMean)>=abs(obs))+1)/(nNull+1);
out.nullCI95=prctile(nullMean,[2.5 97.5]);
end

function S = append_struct_safe(S,sNew)
if isempty(S), S=sNew; return; end
oldFields=fieldnames(S); newFields=fieldnames(sNew);
allFields=unique([oldFields;newFields],'stable');
for iF=1:numel(allFields)
    f=allFields{iF};
    if ~isfield(S,f)
        for i=1:numel(S), S(i).(f)=[]; end
    end
    if ~isfield(sNew,f), sNew.(f)=[]; end
end
S=orderfields(S,allFields); sNew=orderfields(sNew,allFields);
S(end+1)=sNew;
end