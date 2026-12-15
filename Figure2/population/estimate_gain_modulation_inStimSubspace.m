function results = estimate_gain_modulation_inStimSubspace(eventID, cell_spikes, ...
    isnumcontrolled, isOneVectorOut, isincludeopto, nPC, isFig)
% estimate_gain_modulation_inStimSubspace
% -------------------------------------------------------------------------
% Estimate gain modulation for MMN standard and deviant stimuli (45° and 135°)
% within the control stimulation subspace, comparing each stimulus to its
% corresponding control (45°→control45, 135°→control135).
%
% INPUTS:
%   eventID         - struct with fields: stimID, blocktype, deviant, opto
%   cell_spikes     - [trials x neurons] spike counts
%   isnumcontrolled - control selection flag for extract_row_MMNcodition_block
%   isOneVectorOut  - whether to subtract population mean before SVD
%   isincludeopto   - include opto trials (0 = no, 1 = yes)
%   nPC             - # of PCs to use from control subspace (default = all)
%   isFig           - show summary plot (default = 1)
%
% OUTPUT:
%   results struct with fields:
%       .gain_45, .gain_135        mean/SEM for each condition
%       .gainTrial                 per-trial gain values
%       .proj_ctrl, .proj_std, .proj_dev
%       .summary                   summary table
%
% Soyoun Kim (Oct 2025)
% -------------------------------------------------------------------------

if nargin < 7, isFig = 1; end
if nargin < 6 || isempty(nPC), nPC = []; end
isNormSame = 0;
% -------------------------------------------------------------------------
% 1. Estimate control subspace using your function
% -------------------------------------------------------------------------
%isNormSame ==1, Applies the same normalization to control, standard, deviant, opto, and all trials.
if isNormSame ==0
    stimulusDim = estimate_stimDim(eventID, cell_spikes, isnumcontrolled, isOneVectorOut, isincludeopto);
else
    stimulusDim = estimate_stimDim_v1(eventID, cell_spikes, isnumcontrolled, isOneVectorOut, isincludeopto);
end
V_sub = stimulusDim.v_stim;
if ~isempty(nPC)
    nPC = min(size(V_sub,2), nPC);
    V_sub = V_sub(:,1:nPC);
end

% -------------------------------------------------------------------------
% 2. Extract balanced trial indices using your helper
% -------------------------------------------------------------------------
issorted = 1;
row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted);

% -------------------------------------------------------------------------
% 3. Compute mean of control trials and project into subspace
% -------------------------------------------------------------------------
if isNormSame ==0
    idx_ctrl =row.c;
    mu_ctrl = mean(cell_spikes(idx_ctrl,:), 1);

    % Project each condition separately
    proj.c2 = (cell_spikes(row.c2,:) - mu_ctrl) * V_sub;
    proj.s2 = (cell_spikes(row.s2,:) - mu_ctrl) * V_sub;
    proj.d2 = (cell_spikes(row.d2,:) - mu_ctrl) * V_sub;

    proj.c6 = (cell_spikes(row.c6,:) - mu_ctrl) * V_sub;
    proj.s6 = (cell_spikes(row.s6,:) - mu_ctrl) * V_sub;
    proj.d6 = (cell_spikes(row.d6,:) - mu_ctrl) * V_sub;
else
    % -------------------------------------------------------------------------
    % 3. Obtain consistently normalized projections
    % -------------------------------------------------------------------------
    % estimate_stimDim_v1 has already:
    %   1. calculated mean and SD from no-opto control trials;
    %   2. normalized every trial using those control parameters;
    %   3. applied isOneVectorOut, if requested;
    %   4. centered responses using the control-stimulus centroid;
    %   5. projected all trials onto the valid stimulus dimensions.

    %nPC_used = size(V_stim,2);
    allProj = stimulusDim.stim_proj_alltrial(:,1:nPC);

    % Extract projected trials for each condition
    proj.c2 = allProj(row.c2,:);
    proj.s2 = allProj(row.s2,:);
    proj.d2 = allProj(row.d2,:);

    proj.c6 = allProj(row.c6,:);
    proj.s6 = allProj(row.s6,:);
    proj.d6 = allProj(row.d6,:);
end
% Magnitudes (per trial)
mag.c2 = sqrt(sum(proj.c2.^2,2));
mag.s2 = sqrt(sum(proj.s2.^2,2));
mag.d2 = sqrt(sum(proj.d2.^2,2));

mag.c6 = sqrt(sum(proj.c6.^2,2));
mag.s6 = sqrt(sum(proj.s6.^2,2));
mag.d6 = sqrt(sum(proj.d6.^2,2));

% -------------------------------------------------------------------------
% 4. Compute gain relative to *same orientation control*
% -------------------------------------------------------------------------
compute_gain = @(magCond, magCtrl) ...
    struct('mean', mean(magCond)/mean(magCtrl), ...
    'sem', std(magCond/mean(magCtrl))/sqrt(numel(magCond)), ...
    'trial', magCond/mean(magCtrl));

gain45.ctrl = compute_gain(mag.c2, mag.c2);
gain45.std  = compute_gain(mag.s2, mag.c2);
gain45.dev  = compute_gain(mag.d2, mag.c2);

gain135.ctrl = compute_gain(mag.c6, mag.c6);
gain135.std  = compute_gain(mag.s6, mag.c6);
gain135.dev  = compute_gain(mag.d6, mag.c6);

% -------------------------------------------------------------------------
% 5. Plotting
% -------------------------------------------------------------------------
if isFig
    figure('Position',[350 300 600 380]); hold on
    x = [1 2 3 5 6 7];
    y = [gain45.ctrl.mean, gain45.std.mean, gain45.dev.mean, ...
        gain135.ctrl.mean, gain135.std.mean, gain135.dev.mean];
    e = [gain45.ctrl.sem,  gain45.std.sem,  gain45.dev.sem, ...
        gain135.ctrl.sem,  gain135.std.sem,  gain135.dev.sem];

    % Colors: gray (ctrl), blue (std), red (dev)
    col_ctrl = [0.5 0.5 0.5];
    col_std  = [0 0.447 0.741];
    col_dev  = [0.85 0.325 0.098];

    bar(x(1), y(1), 0.8, 'FaceColor', col_ctrl, 'FaceAlpha',0.8);
    bar(x(2), y(2), 0.8, 'FaceColor', col_std,  'FaceAlpha',0.8);
    bar(x(3), y(3), 0.8, 'FaceColor', col_dev,  'FaceAlpha',0.8);
    bar(x(4), y(4), 0.8, 'FaceColor', col_ctrl, 'FaceAlpha',0.8);
    bar(x(5), y(5), 0.8, 'FaceColor', col_std,  'FaceAlpha',0.8);
    bar(x(6), y(6), 0.8, 'FaceColor', col_dev,  'FaceAlpha',0.8);

    errorbar(x, y, e, 'k', 'LineStyle', 'none');
    yline(1,'k--');
    set(gca,'XTick',[2 6],'XTickLabel',{'45°','135°'});
    ylabel('Gain (relative to same-orientation control)');
    title(sprintf('Gain modulation by orientation (nPC=%d)', size(V_sub,2)));
    legend({'Control','Standard','Deviant'},'Location','best');
    box on
end

% -------------------------------------------------------------------------
% 6. Store outputs
% -------------------------------------------------------------------------
results = struct();
results.gain_45  = gain45;
results.gain_135 = gain135;
results.proj     = proj;
results.mag      = mag;
results.trialIndex = row;

results.gainTrial = struct( ...
    'ctrl_45', gain45.ctrl.trial, ...
    'std_45',  gain45.std.trial, ...
    'dev_45',  gain45.dev.trial, ...
    'ctrl_135',gain135.ctrl.trial, ...
    'std_135', gain135.std.trial, ...
    'dev_135', gain135.dev.trial );

results.summary = table( ...
    {'45°-Ctrl';'45°-Std';'45°-Dev';'135°-Ctrl';'135°-Std';'135°-Dev'}, ...
    [gain45.ctrl.mean; gain45.std.mean; gain45.dev.mean; ...
    gain135.ctrl.mean; gain135.std.mean; gain135.dev.mean], ...
    [gain45.ctrl.sem;  gain45.std.sem;  gain45.dev.sem;  ...
    gain135.ctrl.sem;  gain135.std.sem;  gain135.dev.sem], ...
    'VariableNames', {'Condition','Gain','SEM'});

end
