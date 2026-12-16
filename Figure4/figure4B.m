function [ax,results] = figure4B(basepath,varargin)
% Plot control orientation decoding across four population spaces (panel B).
% [ax,r] = figure4B(dataRoot) fits all four bases and decoders from session files.
% Use MATLAB with Statistics and Machine Learning Toolbox. The original
% classifier uses parallel fitting; set useParallel=false for serial fitting.
% Paired-test p-values are printed by default. Set printStats=false to silence them.

if nargin < 1, basepath=[]; end
sessions = figure4_sessions(figure4_data_root(basepath));
p=inputParser;
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'useParallel',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'printStats',true,@(x)islogical(x)&&isscalar(x));
parse(p,varargin{:});
prm=p.Results;
repo=fileparts(mfilename('fullpath'));
oldPath=path; restorePath=onCleanup(@()path(oldPath));
oldRng=rng; restoreRng=onCleanup(@()rng(oldRng));
addpath(fullfile(repo,'helpers'));
rng(1,'twister');

isSingleUnit = 1;
isMUA        = 1;

nFolds       = 5;
nrandom      = 2;
npc_stim     = 7;             % stim/orientation subspace dims
npc_res      = [];             % residual subspace dims
npc_td       = 5;             % top-down Delta subspace dims (rank <= 6)
isOneVectorOut = 0;           % subtract per-condition across-neuron mean in subspace estimation

% For circular error (only used if we can map labels->angles reliably)
angle_list = 22.5:22.5:180;   % length 8

% SVM + accuracy function
SVMfun  = @(XTRAIN,ytrain,XTEST) predict( ...
    fitcecoc(XTRAIN, ytrain, 'Options', statset('UseParallel', prm.useParallel)), XTEST);
acc_fun = @(ytrue, yhat) trace(confusionmat(ytrue,yhat)) / sum(confusionmat(ytrue,yhat),'all');

% Threshold for “good session” screening based on loaded mat (kept from your code)
index_threshold = 0.125;

% Output containers (grow per accepted session)
Sess = struct();
Sess.session_path = {};
Sess.basename     = {};
Sess.ncells       = [];

Full_accuracy = [];
Stim_accuracy = [];
Res_accuracy  = [];
TD_accuracy   = [];

Full_error = [];
Stim_error = [];
Res_error  = [];
TD_error   = [];

Accuracy_r = struct('full',{{}}, 'stim',{{}}, 'res',{{}}, 'td',{{}});
Error_r    = struct('full',{{}}, 'stim',{{}}, 'res',{{}}, 'td',{{}});

for ses = 1:numel(sessions)

    basename = sessions(ses).name;
    session_path = fullfile(sessions(ses).folder, sessions(ses).name);

    % ----------------------------
    % Screen sessions (kept logic)
    accfile = fullfile(session_path,'accuracy_orientation.mat');
    if ~exist(accfile,'file'), continue; end
    S0 = load(accfile);

    if ~isfield(S0,'full_accuracy') || ~isfield(S0,'full_accuracy_r')
        warning('%s missing full_accuracy/full_accuracy_r. Skipping.', accfile);
        continue;
    end

    index = mean(S0.full_accuracy(:)) - mean(S0.full_accuracy_r(:));
    if index < index_threshold
        continue;
    end

    evfile = fullfile(session_path,'eventID.mat');
    if ~exist(evfile,'file'), continue; end
    events=load(evfile,'eventID');
    eventID=events.eventID;


    % Load spikes and unit metadata.
    try
        [spks, celllayer, cellid, blockset] = extract_spikeinfo(session_path, basename, isSingleUnit, isMUA); %#ok<ASGLU>
    catch ME
        warning('extract_spikeinfo failed for %s: %s', session_path, ME.message);
        continue;
    end

    stim_on = eventID.stim_on;
    intervals = [stim_on, stim_on + 0.5];

    % Build trial x cell spike counts in 0-0.5s window
    temp_cs = cell2mat(cellfun(@(x) histc(x, sort(intervals(:))), spks.times, 'UniformOutput', false));
    fr = mean(temp_cs(1:2:end,:))' * 2;  % Hz estimate

    % 5-min bins (FIXED to be valid edges)
    ini_t = min(stim_on);
    fin_t = max(stim_on + 0.5);
    bins5min = ini_t : (5*60) : fin_t;
    if numel(bins5min) < 5
        % too short session for this criterion; still proceed with a weaker filter
        bins5min = linspace(ini_t, fin_t, 10);
    end

    bin5min_spks = cell2mat(cellfun(@(x) histc(x, bins5min), spks.times, 'UniformOutput', false));

    % Cell filter (kept logic)
    cells2keep = ~(sum(bin5min_spks==0) >= size(bin5min_spks,1)/5) & fr' > 0.1 & spks.isCell' == 1;
    ncells = sum(cells2keep);
    if ncells < 50, continue; end

    cell_spikes = temp_cs(1:2:end, cells2keep); % trials x keptcells


    % Build condition rows (your function + your custom fields)
    try
        isnumcontrolled = 1; issorted = 1;
        row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted);
    catch ME
        warning('extract_row_MMNcondition_block failed for %s: %s', session_path, ME.message);
        continue;
    end

    % Ensure required row fields exist before using them later
    req = {'c','c2','c6','co2','co6','d2','d6','do2','do6','s2','s6','so2','so6'};
    if ~all(isfield(row, req))
        warning('Row missing required fields in %s. Skipping.', session_path);
        continue;
    end

    % CONTROL decoding set
    yc = eventID.stimID(row.c);

    % Must have >=2 classes to decode
    ucls = unique(yc);
    if numel(ucls) < 2, continue; end

    % Prepare CV on control trials only
    cv = cvpartition(yc, 'KFold', nFolds);

    % Session index
    itot = size(Full_accuracy,1) + 1;

    Sess.session_path{itot,1} = session_path;
    Sess.basename{itot,1}     = basename;
    Sess.ncells(itot,1)       = ncells;

    % Allocate fold arrays
    Full_accuracy(itot,1:nFolds) = nan;
    Stim_accuracy(itot,1:nFolds) = nan;
    Res_accuracy (itot,1:nFolds) = nan;
    TD_accuracy  (itot,1:nFolds) = nan;

    Full_error(itot,1:nFolds) = nan;
    Stim_error(itot,1:nFolds) = nan;
    Res_error (itot,1:nFolds) = nan;
    TD_error  (itot,1:nFolds) = nan;

    acc_r_full = nan(nFolds, nrandom);
    acc_r_stim = nan(nFolds, nrandom);
    acc_r_res  = nan(nFolds, nrandom);
    acc_r_td   = nan(nFolds, nrandom);

    err_r_full = nan(nFolds, nrandom);
    err_r_stim = nan(nFolds, nrandom);
    err_r_res  = nan(nFolds, nrandom);
    err_r_td   = nan(nFolds, nrandom);

    % ----------------------------
    % CV loop
    for a = 1:nFolds

        trainIdx = training(cv, a);
        testIdx  = test(cv, a);

        labels_tr = yc(trainIdx);
        labels_ts = yc(testIdx);

        rowc_train = row.c(trainIdx);
        rowc_test  = row.c(testIdx);

        % Fold-specific standardization from TRAINING control trials only
        Xtrain_raw = cell_spikes(rowc_train, :);
        Xtest_raw  = cell_spikes(rowc_test,  :);

        mu = mean(Xtrain_raw,1);
        sd = std(Xtrain_raw,[],1) + eps;
        Z = @(X) (X - mu) ./ sd;

        Xtr_full = Z(Xtrain_raw);
        Xts_full = Z(Xtest_raw);

        % =========
        % (1) Build Vstim from TRAINING control trials only
        % =========
        cls_tr = unique(labels_tr);
        meanV = nan(ncells, numel(cls_tr));
        for ii = 1:numel(cls_tr)
            idxi = (labels_tr == cls_tr(ii));
            meanV(:,ii) = mean(Xtr_full(idxi,:), 1)';
        end
        if isOneVectorOut
            meanV0 = meanV - mean(meanV,1);
        else
            meanV0 = meanV;
        end

        [~,~,v_stim] = svd(meanV0', 'econ');
        Vstim = v_stim(:, 1:min(npc_stim, size(v_stim,2)));     % ncells x npc_stim

        % =========
        % (2) Build Vres: null(Vstim') + top PCs in that complement (TRAIN only)
        % =========
        Vnull = null(Vstim');   % ncells x (ncells-npc_stim)
        Xtr_null = Xtr_full * Vnull;
        [~,~,Vr0] = svd(Xtr_null, 'econ');

        if isempty(npc_res)
            Vres = Vnull * Vr0;     % ncells x npc_res
        else
          Vres = Vnull * Vr0(:, 1:min(npc_res, size(Vr0,2)));     % ncells x npc_res
        end

        % =========
        % (3) Build Vtopdown from Delta (TRAIN baselines only; opto from all opto trials)
        %     Delta rows (if available):
        %        do2-d2, do6-d6, so2-s2, so6-s6, co2-c2, co6-c6
        % =========
        Delta = build_Delta_foldSafe(cell_spikes, eventID, row, rowc_train, Z);

        if isempty(Delta)
            Vtd = [];
        else
            Delta0 = Delta;
            if isOneVectorOut
                Delta0 = Delta0 - mean(Delta0,2);
            end
            % equalize row weights
            Delta0 = Delta0 ./ (vecnorm(Delta0,2,2) + eps);

            [~,~,Vtd0] = svd(Delta0, 'econ');
            Vtd = Vtd0(:, 1:min(npc_td, size(Vtd0,2)));  % ncells x npc_td (rank <= 6)
        end

        % =========
        % Decode in each space
        % =========
        % Full
        yhat = SVMfun(Xtr_full, labels_tr, Xts_full);
        Full_accuracy(itot,a) = acc_fun(labels_ts, yhat);
        Full_error(itot,a)    = fold_circular_error(labels_ts, yhat, angle_list);

        % Stim subspace
        Xtr_stim = Xtr_full * Vstim;
        Xts_stim = Xts_full * Vstim;
        yhat = SVMfun(Xtr_stim, labels_tr, Xts_stim);
        Stim_accuracy(itot,a) = acc_fun(labels_ts, yhat);
        Stim_error(itot,a)    = fold_circular_error(labels_ts, yhat, angle_list);

        % Residual subspace
        Xtr_res = Xtr_full * Vres;
        Xts_res = Xts_full * Vres;
        yhat = SVMfun(Xtr_res, labels_tr, Xts_res);
        Res_accuracy(itot,a) = acc_fun(labels_ts, yhat);
        Res_error(itot,a)    = fold_circular_error(labels_ts, yhat, angle_list);

        % Top-down Delta subspace
        if isempty(Vtd)
            TD_accuracy(itot,a) = nan;
            TD_error(itot,a)    = nan;
        else
            Xtr_td = Xtr_full * Vtd;
            Xts_td = Xts_full * Vtd;
            yhat = SVMfun(Xtr_td, labels_tr, Xts_td);
            TD_accuracy(itot,a) = acc_fun(labels_ts, yhat);
            TD_error(itot,a)    = fold_circular_error(labels_ts, yhat, angle_list);
        end

        % =========
        % Shuffles (permute training labels)
        % =========
        for aa = 1:nrandom
            labels_tr_r = labels_tr(randperm(numel(labels_tr)));

            % Full
            yhat = SVMfun(Xtr_full, labels_tr_r, Xts_full);
            acc_r_full(a,aa) = acc_fun(labels_ts, yhat);
            err_r_full(a,aa) = fold_circular_error(labels_ts, yhat, angle_list);

            % Stim
            yhat = SVMfun(Xtr_stim, labels_tr_r, Xts_stim);
            acc_r_stim(a,aa) = acc_fun(labels_ts, yhat);
            err_r_stim(a,aa) = fold_circular_error(labels_ts, yhat, angle_list);

            % Res
            yhat = SVMfun(Xtr_res, labels_tr_r, Xts_res);
            acc_r_res(a,aa) = acc_fun(labels_ts, yhat);
            err_r_res(a,aa) = fold_circular_error(labels_ts, yhat, angle_list);

            % TD
            if isempty(Vtd)
                acc_r_td(a,aa) = nan;
                err_r_td(a,aa) = nan;
            else
                yhat = SVMfun(Xtr_td, labels_tr_r, Xts_td);
                acc_r_td(a,aa) = acc_fun(labels_ts, yhat);
                err_r_td(a,aa) = fold_circular_error(labels_ts, yhat, angle_list);
            end
        end
    end % fold

    % Store per-session shuffle arrays
    Accuracy_r.full{itot} = acc_r_full;  Error_r.full{itot} = err_r_full;
    Accuracy_r.stim{itot} = acc_r_stim;  Error_r.stim{itot} = err_r_stim;
    Accuracy_r.res{itot}  = acc_r_res;   Error_r.res{itot}  = err_r_res;
    Accuracy_r.td{itot}   = acc_r_td;    Error_r.td{itot}   = err_r_td;

    fprintf('OK: %s | ncells=%d | classes=%d\n', basename, ncells, numel(unique(yc)));

end % session


% Summaries (per-session shuffle means)
nSess = size(Full_accuracy,1);
if nSess == 0
    error('No sessions passed criteria.');
end

rn_accuracy_full = nan(nSess,1);
rn_accuracy_stim = nan(nSess,1);
rn_accuracy_res  = nan(nSess,1);
rn_accuracy_td   = nan(nSess,1);

rn_error_full = nan(nSess,1);
rn_error_stim = nan(nSess,1);
rn_error_res  = nan(nSess,1);
rn_error_td   = nan(nSess,1);

for i = 1:nSess
    rn_accuracy_full(i) = mean(Accuracy_r.full{i}(:), 'omitnan');
    rn_accuracy_stim(i) = mean(Accuracy_r.stim{i}(:), 'omitnan');
    rn_accuracy_res(i)  = mean(Accuracy_r.res{i}(:),  'omitnan');
    rn_accuracy_td(i)   = mean(Accuracy_r.td{i}(:),   'omitnan');

    rn_error_full(i) = mean(Error_r.full{i}(:), 'omitnan');
    rn_error_stim(i) = mean(Error_r.stim{i}(:), 'omitnan');
    rn_error_res(i)  = mean(Error_r.res{i}(:),  'omitnan');
    rn_error_td(i)   = mean(Error_r.td{i}(:),   'omitnan');
end

%% ------------------------------------------------------------------------
% Plot accuracy
h = figure('Renderer','painters','Position',[10 200 300 300], ...
    'Visible',prm.visible,'Tag','Figure4B');

data = [ mean(Full_accuracy,2,'omitnan'); ...
         mean(Stim_accuracy,2,'omitnan'); ...
         mean(Res_accuracy,2,'omitnan'); ...
         mean(TD_accuracy,2,'omitnan'); ...
         ]; %rn_accuracy_full

x = [ ones(nSess,1)*1; ...
      ones(nSess,1)*2; ...
      ones(nSess,1)*3; ...
      ones(nSess,1)*4; ...
      ];%ones(nSess,1)*5

colors = zeros(5,3);
colors(1,:) = [0,0,0];       % full
colors(2,:) = [0,0.4,0];        % stimulus subspace
colors(3,:) = [0.5,0.2,0.65];   % off-manifold subspace
colors(4,:) = [1,0.5,0];        % top-down subspace
colors(5,:) = [0.5,0.5,0.5]; % shuffle (full)

scatter_onboxplot(data, x, colors, h);
set(gca,'Xtick',1:4,'XTickLabel',{'full','stimSub','resSub','topdow'});%,'shuffle'
set(gca,'TickDir','out');
ylabel('accuracy of orientation decoding');

% Chance line: if truly 8-way, 0.125; otherwise show 1/median(#classes)
% (We don’t have per-session class count stored as a vector here; quick robust fallback)
%yline(0.125,'k--');
yline(mean(rn_accuracy_res),'k--');
title('orientation decoding');
set(gca,'Tag','Fig4_source_B','Box','off');
% Cache exact existing B comparisons for the manuscript assembly printout.
Fig4B_left={mean(Full_accuracy,2,'omitnan'),mean(Stim_accuracy,2,'omitnan'), ...
    mean(Res_accuracy,2,'omitnan'),mean(TD_accuracy,2,'omitnan'),mean(Full_accuracy,2,'omitnan')};
Fig4B_right={rn_accuracy_full,rn_accuracy_stim,rn_accuracy_res,rn_accuracy_td,mean(Stim_accuracy,2,'omitnan')};
statisticsReport=struct('table',Fig4_paired_statistics( ...
    {'Full vs own shuffle','Stimulus vs own shuffle','Residual vs own shuffle', ...
     'Topdown vs own shuffle','Full vs stimulus'},Fig4B_left,Fig4B_right,repmat({'session'},1,5)), ...
    'status',"ok",'sourceFunction','fig4_orthoganal_opto_v2', ...
    'sessionNames',{Sess.basename},'note','Original two-sided paired t-tests; no mouse clustering or multiplicity correction');
ax=gca;
ax.UserData=struct('statisticsReport',statisticsReport);
results=struct();
results.sessions=Sess;
results.settings=prm;
results.foldAccuracy=struct('full',Full_accuracy,'stim',Stim_accuracy,'res',Res_accuracy,'td',TD_accuracy);
results.shuffleAccuracy=Accuracy_r;
results.foldCircularError=struct('full',Full_error,'stim',Stim_error,'res',Res_error,'td',TD_error);
results.shuffleCircularError=Error_r;
results.sessionShuffleError=[rn_error_full rn_error_stim rn_error_res rn_error_td];
results.statisticsReport=statisticsReport;
if prm.printStats
    tests=statisticsReport.table;
    fprintf('\nFigure 4B two-sided paired t-tests across sessions (raw p-values)\n');
    for k=1:height(tests)
        fprintf('  %s  p = %.12g  n = %d\n',char(tests.Comparison(k)),tests.PValue(k),tests.NPairs(k));
    end
end
end

function Delta = build_Delta_foldSafe(cell_spikes, eventID, row, rowc_train, Z)
% Build Delta using TRAINING-only baselines (non-opto) and all opto trials.
% Returns k x nNeurons matrix, k<=6 depending on available trials.

pairs = { ...
    'do2','d2'; ...
    'do6','d6'; ...
    'so2','s2'; ...
    'so6','s6'; ...
    'co2','c2'; ...
    'co6','c6'  ...
    };

D = [];

for i = 1:size(pairs,1)
    optoField = pairs{i,1};
    baseField = pairs{i,2};

    if ~isfield(row,optoField) || ~isfield(row,baseField)
        continue;
    end

    idx_opto = row.(optoField);                         % opto trials (not in decoding set)
    idx_base = intersect(row.(baseField), rowc_train);  % TRAIN control trials only

    if isempty(idx_opto) || isempty(idx_base)
        continue;
    end

    Xop = Z(cell_spikes(idx_opto,:));
    Xba = Z(cell_spikes(idx_base,:));

    d = mean(Xop,1) - mean(Xba,1);
    D = [D; d]; %#ok<AGROW>
end

Delta = D;
end

function err = fold_circular_error(ytrue, yhat, angle_list)
% Compute mean absolute wrapped angular error in radians.
% Only valid if we can map y labels to angles using angle_list(y).
% If labels are not valid indices, returns NaN.

try
    % This assumes labels are integers usable as indices into angle_list.
    true_angles = angle_list(ytrue);
    pred_angles = angle_list(yhat);

    ddeg = pred_angles - true_angles;
    circ_error_rad = atan2(sin(deg2rad(ddeg)), cos(deg2rad(ddeg)));

    % Fold to [-pi/2, pi/2] (your original logic)
    bad = abs(circ_error_rad) > pi/2;
    circ_error_rad(bad) = abs(circ_error_rad(bad)) - pi;

    err = mean(abs(circ_error_rad), 'omitnan');
catch
    err = nan;
end
end
