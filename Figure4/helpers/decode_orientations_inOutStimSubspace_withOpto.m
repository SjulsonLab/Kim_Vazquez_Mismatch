function results = decode_orientations_inOutStimSubspace_withOpto(eventID, cell_spikes, method, mode, is2_6include, nPC, nPC_residual, nfold, isSummaryPlot, isZscore, isavgPredict)
% Decode orientation using control-defined subspaces (stimulus or residual),
% and test both non-opto MMN trials and opto MMN trials separately.
%
% OUTPUTS:
%   results.control_crossval
%   results.c2m1_crossval        % MMN1 no-opto  : std=row.s6,  dev=row.d2
%   results.c2m2_crossval        % MMN2 no-opto  : std=row.s2,  dev=row.d6
%   results.c2m1_opto_crossval   % MMN1 opto     : std=row.so6, dev=row.do2
%   results.c2m2_opto_crossval   % MMN2 opto     : std=row.so2, dev=row.do6
%
% Soyoun Kim + modified for opto split

if nargin < 3 || isempty(method), method = 'circular'; end
if nargin < 4 || isempty(mode), mode = 'in'; end
if nargin < 5 || isempty(is2_6include), is2_6include = 1; end
if nargin < 6 || isempty(nPC), nPC = 7; end
if nargin < 7 || isempty(nPC_residual), nPC_residual = 200; end
if nargin < 8 || isempty(nfold), nfold = 5; end
if nargin < 9 || isempty(isSummaryPlot), isSummaryPlot = 0; end
if nargin < 10 || isempty(isZscore), isZscore = 0; end
if nargin < 11 || isempty(isavgPredict), isavgPredict = 0; end

%% ------------------------------------------------------------------------
% Trial extraction
% -------------------------------------------------------------------------
issorted = 1;
isnumcontrolled = 1;
row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted);

CVM = (22.5:22.5:180)';
eventID.stimDeg = CVM(eventID.stimID);

%% ------------------------------------------------------------------------
% Select NON-OPTO control trials for training / subspace definition
% -------------------------------------------------------------------------
controlonly = [];

if is2_6include == 1
    for ij = 1:3
        for ii = 1:8
            tmp = find(eventID.blockID == 3*ij & eventID.stimID == ii & eventID.opto == 0);
            if isempty(tmp), continue; end
            nSel = min(40, numel(tmp));
            controlonly = [controlonly; tmp(randperm(numel(tmp), nSel))]; %#ok<AGROW>
        end
    end
else
    tmp = find(eventID.blocktype == 0 & eventID.opto == 0 & eventID.stimID ~= 2 & eventID.stimID ~= 6);
    controlonly = [tmp; row.c2; row.c6];
end
controlonly = sort(unique(controlonly(:)));

X_ctrl = cell_spikes(controlonly,:);
Y_ctrl = eventID.stimDeg(controlonly);

%% ------------------------------------------------------------------------
% Optional control-based z-score
% -------------------------------------------------------------------------
if isZscore
    muC = mean(X_ctrl,1);
    sdC = std(X_ctrl,0,1);
    sdC(sdC==0) = 1;
    X_ctrl = (X_ctrl - muC) ./ sdC;
else
    muC = zeros(1,size(X_ctrl,2));
    sdC = ones(1,size(X_ctrl,2));
end

%% ------------------------------------------------------------------------
% Define stimulus subspace from NON-OPTO control trials
% -------------------------------------------------------------------------
% IMPORTANT:
% estimate_stimDim() in your original code uses whole eventID/cell_spikes and
% may ignore opto internally depending on isincludeopto.
% To make the basis consistent with your original analysis, keep isincludeopto=0.
isnumcontrolled = 1;
isOneVectorOut = 0;
isincludeopto = 0;

stimDim = estimate_stimDim(eventID, cell_spikes, isnumcontrolled, isOneVectorOut, isincludeopto);
Vstim = stimDim.v_stim(:,1:nPC);

switch lower(mode)
    case 'in'
        decodeBasis = Vstim;

    case 'out'
        X_resid = X_ctrl - (X_ctrl * Vstim) * Vstim';
        [~,~,Vres] = svd(X_resid, 'econ');
        decodeBasis = Vres(:, 1:min(nPC_residual, size(Vres,2)));

    otherwise
        error('Mode must be ''in'' or ''out''');
end

X_ctrl_proj = X_ctrl * decodeBasis;

%% ------------------------------------------------------------------------
% (1) Control -> Control cross-validation
% -------------------------------------------------------------------------
cv = cvpartition(numel(Y_ctrl), 'KFold', nfold);
yhat_ctrl = nan(size(Y_ctrl));

for f = 1:cv.NumTestSets
    if is2_6include == 0
        tr = training(cv,f) & Y_ctrl~=45 & Y_ctrl~=135;
    else
        tr = training(cv,f);
    end
    te = test(cv,f);

    mdl = fit_decoder(X_ctrl_proj(tr,:), Y_ctrl(tr), method);

    if isavgPredict == 1
        yhat_ctrl(te) = predict_on_averaged(mdl, X_ctrl_proj(te,:), Y_ctrl(te), method);
    else
        yhat_ctrl(te) = predict_decoder(mdl, X_ctrl_proj(te,:), method);
    end
end

[shift45, R45]   = angular_shift(Y_ctrl(Y_ctrl==45),   yhat_ctrl(Y_ctrl==45));
[shift135, R135] = angular_shift(Y_ctrl(Y_ctrl==135), yhat_ctrl(Y_ctrl==135));

results.control_crossval = struct( ...
    'shift_mean45', shift45, ...
    'shift_consistency45', R45, ...
    'shift_mean135', shift135, ...
    'shift_consistency135', R135, ...
    'ytrue', Y_ctrl, ...
    'yhat', yhat_ctrl, ...
    'mode', mode, ...
    'method', method, ...
    'nPC', nPC, ...
    'isZscore', isZscore);

%% ------------------------------------------------------------------------
% Define MMN test sets: no-opto and opto
% -------------------------------------------------------------------------
mmnSets = struct();

% no-opto
mmnSets(1).name   = 'c2m1_crossval';
mmnSets(1).stdIdx = row.s6;
mmnSets(1).devIdx = row.d2;

mmnSets(2).name   = 'c2m2_crossval';
mmnSets(2).stdIdx = row.s2;
mmnSets(2).devIdx = row.d6;

% opto
mmnSets(3).name   = 'c2m1_opto_crossval';
mmnSets(3).stdIdx = row.so6;
mmnSets(3).devIdx = row.do2;

mmnSets(4).name   = 'c2m2_opto_crossval';
mmnSets(4).stdIdx = row.so2;
mmnSets(4).devIdx = row.do6;

%% ------------------------------------------------------------------------
% Build projected MMN sets
% -------------------------------------------------------------------------
for iSet = 1:numel(mmnSets)
    stdIdx = mmnSets(iSet).stdIdx(:);
    devIdx = mmnSets(iSet).devIdx(:);

    Xstd_raw = cell_spikes(stdIdx,:);
    Xdev_raw = cell_spikes(devIdx,:);

    if isZscore
        Xstd_raw = (Xstd_raw - muC) ./ sdC;
        Xdev_raw = (Xdev_raw - muC) ./ sdC;
    end

    mmnSets(iSet).Xstd = Xstd_raw * decodeBasis;
    mmnSets(iSet).Xdev = Xdev_raw * decodeBasis;
    mmnSets(iSet).Ystd = eventID.stimDeg(stdIdx);
    mmnSets(iSet).Ydev = eventID.stimDeg(devIdx);
end

%% ------------------------------------------------------------------------
% (2) Control -> MMN decoding (no-opto and opto)
% -------------------------------------------------------------------------
for iSet = 1:numel(mmnSets)

    Xstd_all = mmnSets(iSet).Xstd;
    Ystd_all = mmnSets(iSet).Ystd;
    Xdev_all = mmnSets(iSet).Xdev;
    Ydev_all = mmnSets(iSet).Ydev;

    if isempty(Xstd_all) || isempty(Xdev_all)
        results.(mmnSets(iSet).name) = struct( ...
            'acc_std_mean', NaN, 'acc_dev_mean', NaN, ...
            'shift_std_mean', NaN, 'shift_dev_mean', NaN, ...
            'shift_std_consistency', NaN, 'shift_dev_consistency', NaN, ...
            'acc_std_all', NaN, 'acc_dev_all', NaN, ...
            'shift_std_all', NaN, 'shift_dev_all', NaN, ...
            'ytrue_std', Ystd_all, 'ytrue_dev', Ydev_all, ...
            'yhat_std', NaN(size(Ystd_all)), 'yhat_dev', NaN(size(Ydev_all)), ...
            'method', method, 'mode', mode, 'nPC', nPC, 'isZscore', isZscore);
        continue
    end

    acc_std   = nan(nfold,1);
    acc_dev   = nan(nfold,1);
    shift_std = nan(nfold,1);
    shift_dev = nan(nfold,1);
    R_std     = nan(nfold,1);
    R_dev     = nan(nfold,1);

    yhat_std_all = nan(size(Ystd_all,1), nfold);
    yhat_dev_all = nan(size(Ydev_all,1), nfold);

    for f = 1:nfold
        if is2_6include == 0
            tr = training(cv,f) & Y_ctrl~=45 & Y_ctrl~=135;
        else
            tr = training(cv,f);
        end

        mdl = fit_decoder(X_ctrl_proj(tr,:), Y_ctrl(tr), method);

        if isavgPredict == 1
            yhat_std = predict_on_averaged(mdl, Xstd_all, Ystd_all, method);
            yhat_dev = predict_on_averaged(mdl, Xdev_all, Ydev_all, method);
        else
            yhat_std = predict_decoder(mdl, Xstd_all, method);
            yhat_dev = predict_decoder(mdl, Xdev_all, method);
        end

        acc_std(f) = circ_corrcc(2*deg2rad(Ystd_all), 2*deg2rad(yhat_std));
        acc_dev(f) = circ_corrcc(2*deg2rad(Ydev_all), 2*deg2rad(yhat_dev));

        [shift_std(f), R_std(f)] = angular_shift(Ystd_all, yhat_std);
        [shift_dev(f), R_dev(f)] = angular_shift(Ydev_all, yhat_dev);

        yhat_std_all(:,f) = yhat_std;
        yhat_dev_all(:,f) = yhat_dev;
    end

    results.(mmnSets(iSet).name) = struct( ...
        'acc_std_mean', mean(acc_std,'omitnan'), ...
        'acc_dev_mean', mean(acc_dev,'omitnan'), ...
        'shift_std_mean', mean(shift_std,'omitnan'), ...
        'shift_dev_mean', mean(shift_dev,'omitnan'), ...
        'shift_std_consistency', mean(R_std,'omitnan'), ...
        'shift_dev_consistency', mean(R_dev,'omitnan'), ...
        'acc_std_all', acc_std, ...
        'acc_dev_all', acc_dev, ...
        'shift_std_all', shift_std, ...
        'shift_dev_all', shift_dev, ...
        'ytrue_std', Ystd_all, ...
        'ytrue_dev', Ydev_all, ...
        'yhat_std', mean(yhat_std_all,2,'omitnan'), ...
        'yhat_dev', mean(yhat_dev_all,2,'omitnan'), ...
        'method', method, ...
        'mode', mode, ...
        'nPC', nPC, ...
        'isZscore', isZscore);
end

%% ------------------------------------------------------------------------
% Optional summary plot
% -------------------------------------------------------------------------
if isSummaryPlot
    figure('Position',[100 100 1100 350]);

    barData = [ ...
        results.control_crossval.shift_mean45,      results.control_crossval.shift_mean135; ...
        results.c2m1_crossval.shift_std_mean,       results.c2m1_crossval.shift_dev_mean; ...
        results.c2m2_crossval.shift_std_mean,       results.c2m2_crossval.shift_dev_mean; ...
        results.c2m1_opto_crossval.shift_std_mean,  results.c2m1_opto_crossval.shift_dev_mean; ...
        results.c2m2_opto_crossval.shift_std_mean,  results.c2m2_opto_crossval.shift_dev_mean];

    b = bar(barData); hold on
    b(1).FaceColor = 'flat';
    b(2).FaceColor = 'flat';

    % first column
    b(1).CData(1,:) = [1 0.5 0.2];
    b(1).CData(2,:) = [0 0.5 1];
    b(1).CData(3,:) = [1 0.5 0.2];
    b(1).CData(4,:) = [0 0.5 1];
    b(1).CData(5,:) = [1 0.5 0.2];

    % second column
    b(2).CData(1,:) = [0 0.5 1];
    b(2).CData(2,:) = [1 0.5 0.2];
    b(2).CData(3,:) = [0 0.5 1];
    b(2).CData(4,:) = [1 0.5 0.2];
    b(2).CData(5,:) = [0 0.5 1];

    set(gca,'XTickLabel',{'Ctrl','MMN1','MMN2','MMN1-opto','MMN2-opto'},'FontSize',12);
    ylabel('Shifted angle (°)');
    legend({'standard / 45','deviant / 135'},'Location','northoutside','Orientation','horizontal');
    title(sprintf('Control->MMN decoding (%s, mode=%s, z=%d)', method, mode, isZscore), 'FontWeight','bold');
    yline(0,'--k');
    box off
end
end

%% ------------------------------------------------------------------------
% Helper functions
% -------------------------------------------------------------------------
function mdl = fit_decoder(X, y, method)
switch lower(method)
    case 'super'
        nBases = 48;
        phi = linspace(0, 2*pi, nBases+1);
        phi(end) = [];
        kappa = 2;
        theta2 = 2*deg2rad(y);
        Phi = exp(kappa * cos(theta2 - phi));
        lambda = 1;
        W = (Phi' * Phi + lambda * eye(size(Phi,2))) \ (Phi' * X);
        mdl.W = W;
        mdl.phi = phi;
        mdl.kappa = kappa;

    case 'circular'
        y_rad = deg2rad(y);
        Ycs = [cos(2*y_rad), sin(2*y_rad)];
        W = (X' * X + 1e-6 * eye(size(X,2))) \ (X' * Ycs);
        mdl.W = W;
end
end

function yhat_trials = predict_on_averaged(mdl, Xtest, ytest, method)
[uY, ~, ic] = unique(ytest);
Xavg = zeros(numel(uY), size(Xtest,2));
for k = 1:numel(uY)
    Xavg(k,:) = mean(Xtest(ic==k,:),1);
end
yhat_avg = predict_decoder(mdl, Xavg, method);
yhat_trials = yhat_avg(ic);
end

function yhat = predict_decoder(mdl, X, method)
switch lower(method)
    case 'super'
        Phi_est = X / mdl.W';
        theta_grid = linspace(0, 2*pi, 4800);
        template = exp(mdl.kappa * cos(theta_grid - mdl.phi'));
        [~, idx] = max(Phi_est * template, [], 2);
        yhat = rad2deg(theta_grid(idx)/2);

    case 'circular'
        Ypred = X * mdl.W;
        ang2  = atan2(Ypred(:,2), Ypred(:,1));
        yhat  = mod(rad2deg(ang2)/2, 180);
end
end

function [shift_deg, consistency] = angular_shift(y, yhat)
if isempty(y) || isempty(yhat)
    shift_deg = NaN;
    consistency = NaN;
    return
end
d2 = 2*(deg2rad(yhat) - deg2rad(y));
d2 = angle(exp(1i*d2));
[mu2, R2] = circ_mean(d2);
shift_deg = rad2deg(mu2)/2;
consistency = R2;
end
