function results = figure4_context_geometry(basepath, fig_base_path, varargin)
% In-sample off-manifold context geometry for Figure 4.
%
% Companion script for fig_topdown_DCS_opto_geometry_fromSessions.
%
% This version is specifically for:
%
%       novelty axis = off-Vstim component of no-opto D-S
%
% Runs the same D-C-S and optogenetic geometry analysis on the 1-D novelty
% axis that is orthogonal to the full control-defined Vstim manifold.
%
% For each session x orientation case:
%
%       vNovel = muD_no - muS_no
%
%       Poff       = I - Vstim*Vstim'
%       vNovel_off = Poff*vNovel
%       Uoff       = vNovel_off/||vNovel_off||
%
% The same 1-D D-C-S geometry and opto compression analysis is then run on
% this off-manifold novelty axis.
%
% Output:
%   results.offmanifold
%   Optional collectOnManifold=true adds numeric .onmanifold from the same
%   trials/fits; default false preserves the original workflow and plots.
%
% Each contains:
%   .session
%   .summary
%   .fig
%
% Notes:
%   - C is normalized to 0.
%   - No-opto S-D distance is normalized to 1.
%   - Panel C sign-flip tests average the orientation cases within each session.

p = inputParser;
addParameter(p, 'timewin', [0 0.5], @(x)isnumeric(x)&&numel(x)==2);
addParameter(p, 'condition_number', 5, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'index_threshold', 0.125, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'minCells', 50, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'minTrialsPerCond', 3, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'useMedianTrials', false, @(x)islogical(x)||isnumeric(x));
addParameter(p, 'isnumcontrolled', 1, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'isOneVectorOut', 0, @(x)isnumeric(x)&&isscalar(x)&&ismember(x,[0 1]));
addParameter(p, 'collectOnManifold', false, @(x)isscalar(x)&&(islogical(x)||isnumeric(x))&&ismember(x,[0 1]));
addParameter(p, 'nPC', 7, @(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p, 'saveFig', true, @(x)islogical(x)||isnumeric(x));
addParameter(p, 'visible', 'on', @(x)ischar(x)||isstring(x));
addParameter(p, 'rngSeed', 1, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'nRepeats', 100, @(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p, 'nNull', 100000, @(x)isnumeric(x)&&isscalar(x)&&x>=100);
addParameter(p, 'titleStr', 'Off-manifold novelty D-S axis', @(x)ischar(x)||isstring(x));
parse(p, varargin{:});
prm = p.Results;

if prm.saveFig && ~exist(fig_base_path, 'dir')
    mkdir(fig_base_path);
end

rng(prm.rngSeed, 'twister');

% -------------------------------------------------------------------------
% Find sessions
% -------------------------------------------------------------------------
if prm.condition_number == 5
    experiment = dir(fullfile(basepath, '05*'));
elseif prm.condition_number == 15
    experiment = dir(fullfile(basepath, '15*'));
else
    error('Unknown condition_number=%d', prm.condition_number);
end

experiment = experiment([experiment.isdir]);
experiment = experiment(~ismember({experiment.name},{'.','..'}));

if isempty(experiment)
    error('No experiment folder found under %s.', basepath);
end

expPath = fullfile(basepath, experiment(1).name);

sessionlist = dir(fullfile(expPath, '*day*'));
sessionlist = sessionlist([sessionlist.isdir]);
sessionlist = sessionlist(~ismember({sessionlist.name},{'.','..'}));

if isempty(sessionlist)
    d = dir(expPath);
    d = d([d.isdir]);
    d = d(~ismember({d.name},{'.','..'}));
    sessionlist = d;
end

sessList = cellfun(@(x) fullfile(expPath, x), {sessionlist.name}, 'UniformOutput', false);
sessList = sort(sessList(:));
nSess = numel(sessList);

fprintf('Found %d sessions in %s\n', nSess, expPath);

% -------------------------------------------------------------------------
% Containers
% -------------------------------------------------------------------------
session_off_all = struct([]);
session_on_all = struct([]);

% -------------------------------------------------------------------------
% Run session x orientation, repeated
% -------------------------------------------------------------------------
for iRep = 1:prm.nRepeats

    fprintf('\n================ Repeat %d/%d ================\n', iRep, prm.nRepeats);

    session_off = struct([]);
    session_on = struct([]);

    for iSess = 1:nSess
        sessPath = sessList{iSess};
        [~, sessName] = fileparts(sessPath);

        fprintf('\n[%d/%d] %s\n', iSess, nSess, sessName);

        try
            dat = GET_SESSION_TRIAL_MATRICES(sessPath, prm.timewin, ...
                'condition_number', prm.condition_number, ...
                'index_threshold', prm.index_threshold, ...
                'minCells', prm.minCells);
        catch ME
            warning('Skipping %s: %s', sessName, ME.message);
            continue;
        end

        try
            condArray = extract_condition_matrices_from_dat(dat);
        catch ME
            warning('Could not extract fields for %s: %s', sessName, ME.message);
            continue;
        end

        % Fit Vstim and transform all conditions into the same coordinates.
        try
            [eventID,cell_spikes] = load_population_for_manifold(sessPath,prm);
            if size(cell_spikes,2) ~= dat.nCells
                error(['GET_SESSION_TRIAL_MATRICES returned %d cells, but ' ...
                    'manifold loading returned %d.'],dat.nCells,size(cell_spikes,2));
            end
            stimulusDim = fit_stimulus_manifold(eventID,cell_spikes,prm);
            condArray = normalize_condArray(condArray,stimulusDim,prm.isOneVectorOut);
            nPC_used = min(prm.nPC,size(stimulusDim.v_stim,2));
            Vstim = stimulusDim.v_stim(:,1:nPC_used);
        catch ME
            warning('Skipping %s: could not build Vstim: %s',sessName,ME.message);
            continue;
        end

        for iOri = 1:numel(condArray)

            cond = condArray(iOri);
            oriLabel = cond.ori;

            ntr = [size(cond.S_no,2), size(cond.C_no,2), size(cond.D_no,2), ...
                size(cond.S_op,2), size(cond.C_op,2), size(cond.D_op,2)];

            if any(ntr < prm.minTrialsPerCond)
                warning('Skipping %s ori %s: too few trials.', sessName, oriLabel);
                continue;
            end

            muS_no = trial_average(cond.S_no, prm.useMedianTrials);
            muC_no = trial_average(cond.C_no, prm.useMedianTrials);
            muD_no = trial_average(cond.D_no, prm.useMedianTrials);

            muS_op = trial_average(cond.S_op, prm.useMedianTrials);
            muC_op = trial_average(cond.C_op, prm.useMedianTrials);
            muD_op = trial_average(cond.D_op, prm.useMedianTrials);

            % -------------------------------------------------------------
            % Novelty D-S vector
            % -------------------------------------------------------------
            vNovel = muD_no - muS_no;

            % -------------------------------------------------------------
            % Remove the complete selected Vstim manifold.
            % -------------------------------------------------------------
            vNovel_off = vNovel - Vstim*(Vstim'*vNovel);
            norm_off = norm(vNovel_off);

            if norm_off < eps
                warning('Skipping %s ori %s: near-zero off-manifold novelty component.',sessName,oriLabel);
            else
                U_offNovel = vNovel_off/norm_off;
                out_off = analyze_one_axis( ...
                    U_offNovel, ...
                    muS_no, muC_no, muD_no, ...
                    muS_op, muC_op, muD_op);
                sNew = package_session_output( ...
                    out_off,sessPath,sessName,oriLabel,iRep, ...
                    U_offNovel,Vstim,vNovel,vNovel_off,nPC_used,ntr);
                session_off = append_struct_safe(session_off,sNew);
                % Optional numeric ON counterpart, from the EXACT same means,
                % controls and draw. No extra sampling/RNG or OFF changes.
                if prm.collectOnManifold
                    vNovel_on = Vstim*(Vstim'*vNovel);
                    norm_on = norm(vNovel_on);
                    if norm_on < eps
                        warning('Skipping ON %s ori %s: near-zero on-manifold S-D component.',sessName,oriLabel);
                    else
                        U_on = vNovel_on/norm_on;
                        out_on = analyze_one_axis(U_on,muS_no,muC_no,muD_no,muS_op,muC_op,muD_op);
                        sOn = package_session_output(out_on,sessPath,sessName,oriLabel,iRep, ...
                            U_on,Vstim,vNovel,vNovel_off,nPC_used,ntr);
                        session_on = append_struct_safe(session_on,sOn);
                    end
                end
            end
        end
    end

    if isempty(session_off_all)
        session_off_all = session_off;
    else
        session_off_all = [session_off_all,session_off]; %#ok<AGROW>
    end
    if prm.collectOnManifold
        if isempty(session_on_all)
            session_on_all = session_on;
        elseif ~isempty(session_on)
            session_on_all = [session_on_all,session_on]; %#ok<AGROW>
        end
    end
end

% -------------------------------------------------------------------------
% Average repeats
% -------------------------------------------------------------------------
session_off_rep = session_off_all;
session_off = average_session_repeats_1D(session_off_all);
if isempty(session_off), error('No valid off-manifold novelty cases.'); end

% -------------------------------------------------------------------------
% Summarize and plot each subspace
% -------------------------------------------------------------------------
results = struct();
results.parameters = prm;

plotParams=prm;
plotParams.visible='off';
[summary_off,fig_off] = summarize_and_plot_1D(session_off,plotParams,fig_base_path, ...
    'novelty_offVstim','Off-manifold novelty axis');
[summary_off_opposite,fig_off_opposite] = summarize_and_plot_closeToOpposite_1D( ...
    session_off,plotParams,fig_base_path,'novelty_offVstim','Off-manifold novelty axis');

results.offmanifold.session = session_off;
results.offmanifold.session_rep = session_off_rep;
results.offmanifold.summary = summary_off;
results.offmanifold.fig = fig_off;
results.offmanifold.summary_closeToOpposite = summary_off_opposite;
results.offmanifold.fig_closeToOpposite = fig_off_opposite;
if prm.collectOnManifold
    results.onmanifold.session = average_session_repeats_1D(session_on_all);
    results.onmanifold.session_rep = session_on_all;
    results.onmanifold.axisDefinition = 'Normalized ON component of the same no-opto D-S; in-sample';
end

end

% =========================================================================
% Core one-axis analysis
% =========================================================================

function out = analyze_one_axis(U, muS_no, muC_no, muD_no, muS_op, muC_op, muD_op)

zS_no = U' * muS_no;
zC_no = U' * muC_no;
zD_no = U' * muD_no;

zS_op = U' * muS_op;
zC_op = U' * muC_op;
zD_op = U' * muD_op;

% Sign-flip axis so no-opto D > S
if (zD_no - zS_no) < 0
    U = -U;

    zS_no = -zS_no;
    zC_no = -zC_no;
    zD_no = -zD_no;

    zS_op = -zS_op;
    zC_op = -zC_op;
    zD_op = -zD_op;
end

isDCS_no = (zD_no > zC_no) && (zC_no > zS_no);
isDCS_op = (zD_op > zC_op) && (zC_op > zS_op);

tC_no = (zC_no - zS_no) / max((zD_no - zS_no), eps);
tC_op = (zC_op - zS_op) / max((zD_op - zS_op), eps);

span_no = abs(zD_no - zS_no);
span_op = abs(zD_op - zS_op);

dD_no = abs(zD_no - zC_no);
dD_op = abs(zD_op - zC_op);

dS_no = abs(zS_no - zC_no);
dS_op = abs(zS_op - zC_op);

signedD_no = zD_no - zC_no;
signedD_op = zD_op - zC_op;

signedS_no = zS_no - zC_no;
signedS_op = zS_op - zC_op;

centerErr_no = abs(zC_no - (zD_no + zS_no)/2) / max(span_no, eps);
centerErr_op = abs(zC_op - (zD_op + zS_op)/2) / max(span_op, eps);

vDC_no = zD_no - zC_no;
vSC_no = zS_no - zC_no;
cosDCS_no = sign(vDC_no * vSC_no);

vDC_op = zD_op - zC_op;
vSC_op = zS_op - zC_op;
cosDCS_op = sign(vDC_op * vSC_op);

shiftD_toCno = abs(zD_op - zC_no) - abs(zD_no - zC_no);
shiftS_toCno = abs(zS_op - zC_no) - abs(zS_no - zC_no);
shiftC_toCno = abs(zC_op - zC_no);

asym_no = abs(zD_no - zC_no) - abs(zS_no - zC_no);
asym_op = abs(zD_op - zC_op) - abs(zS_op - zC_op);

out = struct();

out.U = U;

out.zS_no = zS_no;
out.zC_no = zC_no;
out.zD_no = zD_no;

out.zS_op = zS_op;
out.zC_op = zC_op;
out.zD_op = zD_op;

out.isDCS_no = isDCS_no;
out.isDCS_op = isDCS_op;

out.tC_no = tC_no;
out.tC_op = tC_op;

out.span_no = span_no;
out.span_op = span_op;

out.dD_no = dD_no;
out.dD_op = dD_op;

out.dS_no = dS_no;
out.dS_op = dS_op;

out.centerErr_no = centerErr_no;
out.centerErr_op = centerErr_op;

out.cosDCS_no = cosDCS_no;
out.cosDCS_op = cosDCS_op;

out.shiftD_toCno = shiftD_toCno;
out.shiftS_toCno = shiftS_toCno;
out.shiftC_toCno = shiftC_toCno;

out.asym_no = asym_no;
out.asym_op = asym_op;

out.signedD_no = signedD_no;
out.signedD_op = signedD_op;

out.signedS_no = signedS_no;
out.signedS_op = signedS_op;

end

% =========================================================================
% Package session output
% =========================================================================

function s = package_session_output(out,sessPath,sessName,oriLabel,iRep, ...
    U_component,Vstim,vNovel,vNovel_off,nPC_used,ntr)

s = struct();

s.sessPath = sessPath;
s.sessName = sessName;
s.ori = oriLabel;
s.caseLabel = sprintf('%s_%s', sessName, oriLabel);
s.repeatIndex = iRep;

s.U_td = U_component;
s.Vstim = Vstim;
s.vNovel = vNovel;
s.vNovel_off = vNovel_off;
s.fracNovelOffManifold = norm(vNovel_off)^2/max(norm(vNovel)^2,eps);
s.nPC_used = nPC_used;

f = fieldnames(out);
for i = 1:numel(f)
    s.(f{i}) = out.(f{i});
end

s.nTrials = struct( ...
    'S_no', ntr(1), ...
    'C_no', ntr(2), ...
    'D_no', ntr(3), ...
    'S_op', ntr(4), ...
    'C_op', ntr(5), ...
    'D_op', ntr(6));

end

% =========================================================================
% Fit the control-defined stimulus manifold and normalize responses
% =========================================================================

function stimulusDim = fit_stimulus_manifold(eventID,cell_spikes,prm)
if exist('estimate_stimDim_v1','file') == 2
    stimulusDim = estimate_stimDim_v1(eventID,cell_spikes, ...
        prm.isnumcontrolled,prm.isOneVectorOut,0);
elseif exist('estimate_stimDim','file') == 2
    warning(['estimate_stimDim_v1 was not found; using estimate_stimDim. ' ...
        'Confirm that it uses one control-fitted normalization.']);
    stimulusDim = estimate_stimDim(eventID,cell_spikes, ...
        prm.isnumcontrolled,prm.isOneVectorOut,0);
else
    error('Neither estimate_stimDim_v1 nor estimate_stimDim is on the MATLAB path.');
end
required = {'v_stim','controlMean','controlSD','manifoldCenter','invalidNeuron'};
if ~all(isfield(stimulusDim,required))
    error(['Stimulus-manifold function must return v_stim, controlMean, ' ...
        'controlSD, manifoldCenter, and invalidNeuron.']);
end
end

function condArray = normalize_condArray(condArray,stimulusDim,isOneVectorOut)
fields = {'S_no','C_no','D_no','S_op','C_op','D_op'};
for k = 1:numel(condArray)
    for iF = 1:numel(fields)
        f = fields{iF};
        X = condArray(k).(f)';
        X = (X-stimulusDim.controlMean)./stimulusDim.controlSD;
        X(:,stimulusDim.invalidNeuron) = 0;
        if isOneVectorOut, X = X-mean(X,2,'omitnan'); end
        X = X-stimulusDim.manifoldCenter;
        condArray(k).(f) = X';
    end
end
end

function [eventID,cell_spikes] = load_population_for_manifold(sessPath,prm)
% Exactly matches the unit filter in GET_SESSION_TRIAL_MATRICES.
[~,basename,ext] = fileparts(sessPath);
basename = [basename ext];
tmp = load(fullfile(sessPath,'eventID.mat'),'eventID');
eventID = tmp.eventID;
if ~isfield(eventID,'trialNinBlock')
    eventID.trialNinBlock = zeros(size(eventID.blockID));
    for ib = unique(eventID.blockID(:))'
        idx = eventID.blockID==ib;
        eventID.trialNinBlock(idx) = (1:sum(idx))';
    end
end
[spks,~,~,~] = extract_spikeinfo(sessPath,basename,1,1);
stim_on = eventID.stim_on(:);
t0 = stim_on+prm.timewin(1);
t1 = stim_on+prm.timewin(2);
intervals = sort([t0;t1]);
temp_cs = cell2mat(cellfun(@(x)histc(x,intervals),spks.times, ...
    'UniformOutput',false));
cell_spikes_all = temp_cs(1:2:end,:);
fr = mean(cell_spikes_all,1)'./diff(prm.timewin);
ini_t = min(stim_on);
fin_t = max(stim_on+prm.timewin(2));
bins5min = ini_t:300:fin_t;
if numel(bins5min)<5, bins5min = linspace(ini_t,fin_t,10); end
bin5 = cell2mat(cellfun(@(x)histc(x,bins5min),spks.times, ...
    'UniformOutput',false));
cells2keep = ~(sum(bin5==0)>=size(bin5,1)/5) & ...
    fr'>0.1 & spks.isCell'==1;
cell_spikes = cell_spikes_all(:,cells2keep);
if size(cell_spikes,2)<prm.minCells
    error('Too few cells after filtering: %d < %d.', ...
        size(cell_spikes,2),prm.minCells);
end
end

% =========================================================================
% Summarize and plot
% =========================================================================

function [summary, fh] = summarize_and_plot_1D(session, prm, fig_base_path, prefix, titleName)

nKeep = numel(session);

fprintf('\n%s: kept %d cases from %d sessions.\n', ...
    titleName, nKeep, numel(unique({session.sessName})));

isDCS_no = arrayfun(@(s)s.isDCS_no, session)';
isDCS_op = arrayfun(@(s)s.isDCS_op, session)';

span_no = arrayfun(@(s)s.span_no, session)';
span_op = arrayfun(@(s)s.span_op, session)';

dD_no = arrayfun(@(s)s.dD_no, session)';
dD_op = arrayfun(@(s)s.dD_op, session)';

dS_no = arrayfun(@(s)s.dS_no, session)';
dS_op = arrayfun(@(s)s.dS_op, session)';

centerErr_no = arrayfun(@(s)s.centerErr_no, session)';
centerErr_op = arrayfun(@(s)s.centerErr_op, session)';

tC_no = arrayfun(@(s)s.tC_no, session)';
tC_op = arrayfun(@(s)s.tC_op, session)';

cosDCS_no = arrayfun(@(s)s.cosDCS_no, session)';
cosDCS_op = arrayfun(@(s)s.cosDCS_op, session)';

shiftD_toCno = arrayfun(@(s)s.shiftD_toCno, session)';
shiftS_toCno = arrayfun(@(s)s.shiftS_toCno, session)';
shiftC_toCno = arrayfun(@(s)s.shiftC_toCno, session)';

signedD_no = arrayfun(@(s)s.signedD_no, session)';
signedD_op = arrayfun(@(s)s.signedD_op, session)';

signedS_no = arrayfun(@(s)s.signedS_no, session)';
signedS_op = arrayfun(@(s)s.signedS_op, session)';

fracNovelOffManifold = arrayfun(@(s)s.fracNovelOffManifold,session)';

oriLabels = {session.ori};

summary = struct();
summary.nCases = nKeep;
summary.nSessions = numel(unique({session.sessName}));
summary.nOri45 = sum(strcmp(oriLabels, '45'));
summary.nOri135 = sum(strcmp(oriLabels, '135'));

summary.fracDCS_no = mean(isDCS_no);
summary.fracDCS_op = mean(isDCS_op);

summary.binom_no = simple_binom_test(sum(isDCS_no), nKeep, 0.5);
summary.binom_op = simple_binom_test(sum(isDCS_op), nKeep, 0.5);

summary.span = paired_test(span_no, span_op);
summary.dD = paired_test(dD_no, dD_op);
summary.dS = paired_test(dS_no, dS_op);
summary.centerErr = paired_test(centerErr_no, centerErr_op);
summary.tC = paired_test(tC_no, tC_op);
summary.cosDCS = paired_test(cosDCS_no, cosDCS_op);

summary.shiftD_toCno = one_sample_test(shiftD_toCno, 0);
summary.shiftS_toCno = one_sample_test(shiftS_toCno, 0);
summary.shiftC_toCno = one_sample_test(shiftC_toCno, 0);

summary.signedD = paired_test(signedD_no, signedD_op);
summary.signedS = paired_test(signedS_no, signedS_op);

summary.fracNovelOffManifold = one_sample_test(fracNovelOffManifold,0);

% -------------------------------------------------------------------------
% Figure coordinates
% -------------------------------------------------------------------------
zS_no_1 = arrayfun(@(s)s.zS_no(1) - s.zC_no(1), session)';
zC_no_1 = zeros(size(zS_no_1));
zD_no_1 = arrayfun(@(s)s.zD_no(1) - s.zC_no(1), session)';

% Relative to opto C
zS_op_1 = arrayfun(@(s)s.zS_op(1) - s.zC_op(1), session)';
zC_op_1 = zeros(size(zS_op_1));
zD_op_1 = arrayfun(@(s)s.zD_op(1) - s.zC_op(1), session)';

% Relative to no-opto C
zS_op_2 = arrayfun(@(s)s.zS_op(1) - s.zC_no(1), session)';
zD_op_2 = arrayfun(@(s)s.zD_op(1) - s.zC_no(1), session)';

sd_no_1 = abs(zD_no_1 - zS_no_1);

bad = sd_no_1 < eps | isnan(sd_no_1) | ...
    ~isfinite(zS_no_1) | ~isfinite(zD_no_1) | ...
    ~isfinite(zS_op_2) | ~isfinite(zD_op_2);

valid = ~bad;
validSessNames = {session(valid).sessName};

zS_no_1 = zS_no_1(valid) ./ sd_no_1(valid);
zC_no_1 = zC_no_1(valid) ./ sd_no_1(valid);
zD_no_1 = zD_no_1(valid) ./ sd_no_1(valid);

zS_op_1 = zS_op_1(valid) ./ sd_no_1(valid);
zC_op_1 = zC_op_1(valid) ./ sd_no_1(valid);
zD_op_1 = zD_op_1(valid) ./ sd_no_1(valid);

zS_op_2 = zS_op_2(valid) ./ sd_no_1(valid);
zD_op_2 = zD_op_2(valid) ./ sd_no_1(valid);

nPlot = numel(zD_no_1);

% -------------------------------------------------------------------------
% Null tests
% -------------------------------------------------------------------------
null_D_vs_C = session_level_signflip(zD_no_1,validSessNames,prm.nNull);
null_S_vs_C = session_level_signflip(zS_no_1,validSessNames,prm.nNull);

summary.panel1_D_vs_C_null = null_D_vs_C;
summary.panel1_S_vs_C_null = null_S_vs_C;

dDist_no = abs(zD_no_1);
dDist_op = abs(zD_op_2);
dDistDiff = dDist_op - dDist_no;

null_DcloserC = session_level_signflip(dDistDiff,validSessNames,prm.nNull);
summary.panel2_DcloserC_null = null_DcloserC;
summary.panel2_DcloserC_null.mean_Ddist_no = mean(dDist_no, 'omitnan');
summary.panel2_DcloserC_null.mean_Ddist_op = mean(dDist_op, 'omitnan');

sDist_no = abs(zS_no_1);
sDist_op = abs(zS_op_2);
sDistDiff = sDist_op - sDist_no;

null_ScloserC = session_level_signflip(sDistDiff,validSessNames,prm.nNull);
summary.panel3_ScloserC_null = null_ScloserC;
summary.panel3_ScloserC_null.mean_Sdist_no = mean(sDist_no, 'omitnan');
summary.panel3_ScloserC_null.mean_Sdist_op = mean(sDist_op, 'omitnan');

dSignedDiff = zD_op_2 - zD_no_1;
null_Dsigned = session_level_signflip(dSignedDiff,validSessNames,prm.nNull);
summary.panel2_Dsigned_null = null_Dsigned;

sSignedDiff = zS_op_2 - zS_no_1;
null_Ssigned = session_level_signflip(sSignedDiff,validSessNames,prm.nNull);
summary.panel3_Ssigned_null = null_Ssigned;

% -------------------------------------------------------------------------
% Figure
% -------------------------------------------------------------------------
fh = figure('Color','w', 'Visible', prm.visible, 'Position', [100 80 600 300]);
tiledlayout(1,2, 'TileSpacing', 'compact', 'Padding', 'compact');

col_S  = [ 20/255, 180/255, 220/255 ];
col_D  = [236/255, 29/255, 127/255];
col_So =  [1.0 0.5 0];
col_Do = [1.0 0.5 0];

% Panel 1
nexttile(1); hold on;
title(titleName);
ylabel('Projection relative to C');
yline(0,'k--');

jit = (rand(nPlot,1)-0.5)/10;
x0 = 1 + jit;

scatter(x0, zD_no_1, 50, ...
    'MarkerFaceColor', col_D, ...
    'MarkerEdgeColor', 'none');

scatter(x0+1, zS_no_1, 50, ...
    'MarkerFaceColor', col_S, ...
    'MarkerEdgeColor', 'none');

[mD, eD] = mean_and_error(zD_no_1, 'sem');
[mS, eS] = mean_and_error(zS_no_1, 'sem');

errorbar(1, mD, eD, 'ko', ...
    'MarkerFaceColor', 'w', ...
    'LineWidth', 2, ...
    'CapSize', 12);

errorbar(2, mS, eS, 'ko', ...
    'MarkerFaceColor', 'w', ...
    'LineWidth', 2, ...
    'CapSize', 12);

yl = ylim;
yrange = yl(2) - yl(1);

text(1, yl(2) - 0.08*yrange, ...
    sprintf('D>C: p=%4g', null_D_vs_C.p_high), ...
    'HorizontalAlignment','center', ...
    'FontWeight','bold', ...
    'Color', col_D);

text(2, yl(2) - 0.08*yrange, ...
    sprintf('S<C: p=%4g', null_S_vs_C.p_low), ...
    'HorizontalAlignment','center', ...
    'FontWeight','bold', ...
    'Color', col_S);

set(gca, 'XTick', 1:2, 'XTickLabel', {'D','S'});
xlim([0.5,2.5]);
box off;

% Panel 2
nexttile(2); hold on;
ylabel('Projection relative to no-opto C');
yline(0,'k--');

jit = (rand(nPlot,1)-0.5)/10;
x0 = 1 + jit;

for ii = 1:nPlot
    plot([x0(ii) x0(ii)+1], [zD_no_1(ii) zD_op_2(ii)], '-', ...
        'Color', [0.7,0.7,0.7], ...
        'LineWidth', 0.8);
end

scatter(x0, zD_no_1, 50, ...
    'MarkerFaceColor', col_D, ...
    'MarkerEdgeColor', 'none');

scatter(x0+1, zD_op_2, 50, ...
    'MarkerFaceColor', col_Do, ...
    'MarkerEdgeColor', 'none');

[mDno, eDno] = mean_and_error(zD_no_1, 'sem');
[mDop, eDop] = mean_and_error(zD_op_2, 'sem');
% mDno = median(zD_no_1); mDop = median(zD_op_2);
plot([1 2], [mDno mDop], '-',  'Color', [0,0,0],   'LineWidth', 2);

scatter(1, mDno, 70,  'MarkerFaceColor', col_D,  'MarkerEdgeColor', 'k');
scatter(2, mDop, 70,  'MarkerFaceColor', col_Do,  'MarkerEdgeColor', 'k');

% errorbar(1, mDno, eDno, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);
%
% errorbar(2, mDop, eDop, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);
%
% yl = ylim;
% yrange = yl(2) - yl(1);

% text(1.5, yl(2) + 0.05*yrange, ...
%     sprintf('|D_{opto}-C|<|D-C|: p=%s', pstr(null_DcloserC.p_low)), ...
%     'HorizontalAlignment','center', ...
%     'FontWeight','bold');
%
% text(1.5, yl(2) + 0.00*yrange, ...
%     sprintf('D_{opto}<D: p=%s', pstr(null_Dsigned.p_low)), ...
%     'HorizontalAlignment','center', ...
%     'FontWeight','bold');

% set(gca, 'XTick', 1:2, 'XTickLabel', {'D','D_{opto}'});
% xlim([0.5,4.5]);
% box off;
%ylim([-0.4,1.2]);

% Panel 3
%nexttile(3); hold on;
%ylabel('Projection relative to no-opto C');
%yline(0,'k--');

jit = (rand(nPlot,1)-0.5)/10;
x0 = 3 + jit;

for ii = 1:nPlot
    plot([x0(ii) x0(ii)+1], [zS_no_1(ii) zS_op_2(ii)], '-', ...
        'Color', [0.7,0.7,0.7], ...
        'LineWidth', 0.8);
end

scatter(x0, zS_no_1, 50, ...
    'MarkerFaceColor', col_S, ...
    'MarkerEdgeColor', 'none');

scatter(x0+1, zS_op_2, 50, ...
    'MarkerFaceColor', col_So, ...
    'MarkerEdgeColor', 'none');

[mSno, eSno] = mean_and_error(zS_no_1, 'sem');
[mSop, eSop] = mean_and_error(zS_op_2, 'sem');
%   mSno = median(zS_no_1); mSop = median(zS_op_2);

plot([3 4], [mSno mSop], '-',  'Color', [0,0,0],   'LineWidth', 2);

scatter(4, mSop, 70, 'MarkerFaceColor', col_So,  'MarkerEdgeColor', 'k');
scatter(3, mSno, 70, 'MarkerFaceColor', col_S,  'MarkerEdgeColor', 'k');

% errorbar(1, mSno, eSno, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);
%
% errorbar(2, mSop, eSop, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);

% yl = ylim;
% yrange = yl(2) - yl(1);
%
% text(1.5, yl(2) + 0.05*yrange, ...
%     sprintf('|S_{opto}-C|<|S-C|: p=%s', pstr(null_ScloserC.p_low)), ...
%     'HorizontalAlignment','center', ...
%     'FontWeight','bold');
%
% text(1.5, yl(2) + 0.00*yrange, ...
%     sprintf('S_{opto}>S: p=%s', pstr(null_Ssigned.p_high)), ...
%     'HorizontalAlignment','center', ...
%     'FontWeight','bold');

set(gca, 'XTick', 1:4, 'XTickLabel', {'D','D_{opto}','S','S_{opto}'});
xlim([0.5,4.5]);
box off;
title(sprintf('D_{opto} toward C: p=%s; S_{opto} toward C: p=%s', ...
    pstr(null_DcloserC.p_low),pstr(null_ScloserC.p_low)));

% sgtitle(sprintf('%s | repeats = %d | null = %d', ...
%     titleName, prm.nRepeats, prm.nNull), ...
%     'FontWeight','bold');
set(gca,'TickDir','out');

% -------------------------------------------------------------------------
% Save
% -------------------------------------------------------------------------
if prm.saveFig
    fbase = fullfile(fig_base_path, ...
        sprintf('%s_DCS_rep%d_null%d', prefix, prm.nRepeats, prm.nNull));

    saveas(fh, [fbase '.png']);
    print(fh, [fbase '.pdf'], '-dpdf', '-r600');
end

end

% ============================================================
% Local helper functions
% ============================================================

function condArray = extract_condition_matrices_from_dat(dat)

requiredFields = { ...
    'S45_no','C45_no','D45_no','S45_op','C45_op','D45_op', ...
    'S135_no','C135_no','D135_no','S135_op','C135_op','D135_op'};

for i = 1:numel(requiredFields)
    if ~isfield(dat, requiredFields{i})
        error('Missing required dat field: %s', requiredFields{i});
    end
end

oris = {'45','135'};
condArray = struct([]);

for k = 1:numel(oris)
    o = oris{k};
    condArray(k).ori = o;

    condArray(k).S_no = ensure_cells_by_trials(dat.(['S' o '_no']), dat.nCells);
    condArray(k).C_no = ensure_cells_by_trials(dat.(['C' o '_no']), dat.nCells);
    condArray(k).D_no = ensure_cells_by_trials(dat.(['D' o '_no']), dat.nCells);

    condArray(k).S_op = ensure_cells_by_trials(dat.(['S' o '_op']), dat.nCells);
    condArray(k).C_op = ensure_cells_by_trials(dat.(['C' o '_op']), dat.nCells);
    condArray(k).D_op = ensure_cells_by_trials(dat.(['D' o '_op']), dat.nCells);
end

end

function X = ensure_cells_by_trials(X, nCells)

if isempty(X)
    error('Encountered empty matrix.');
end

if size(X,1) == nCells
    return;
elseif size(X,2) == nCells
    X = X';
else
    error('Matrix size [%d x %d] does not match nCells=%d.', ...
        size(X,1), size(X,2), nCells);
end

end

function mu = trial_average(X, useMedianTrials)

if useMedianTrials
    mu = median(X, 2, 'omitnan');
else
    mu = mean(X, 2, 'omitnan');
end

mu = mu(:);

end

function out = paired_test(a, b)

a = a(:);
b = b(:);

good = isfinite(a) & isfinite(b);
a = a(good);
b = b(good);

out = struct('test','none','p',nan,'n',numel(a), ...
    'mean_no',mean(a,'omitnan'), ...
    'mean_op',mean(b,'omitnan'), ...
    'median_no',median(a,'omitnan'), ...
    'median_op',median(b,'omitnan'));

if numel(a) < 2
    return;
end

d = b - a;

if numel(d) >= 4
    try
        [h_norm, p_norm] = lillietest(d);
    catch
        h_norm = 1;
        p_norm = nan;
    end
else
    h_norm = 1;
    p_norm = nan;
end

if h_norm == 0
    [~, pval] = ttest(a, b);
    out.test = 'paired t-test';
else
    pval = signrank(a, b);
    out.test = 'sign-rank';
end

out.p = pval;
out.normality_p = p_norm;

end

function out = one_sample_test(x, mu0)

x = x(:);
x = x(isfinite(x));

out = struct('test','none','p',nan,'n',numel(x), ...
    'mean',mean(x,'omitnan'), ...
    'median',median(x,'omitnan'));

if numel(x) < 2
    return;
end

if numel(x) >= 4
    try
        [h_norm, p_norm] = lillietest(x - mu0);
    catch
        h_norm = 1;
        p_norm = nan;
    end
else
    h_norm = 1;
    p_norm = nan;
end

if h_norm == 0
    [~, pval] = ttest(x, mu0);
    out.test = 'one-sample t-test';
else
    pval = signrank(x, mu0);
    out.test = 'sign-rank vs 0';
end

out.p = pval;
out.normality_p = p_norm;

end

function p = simple_binom_test(k, n, p0)

if n <= 0
    p = nan;
    return;
end

pk = binopdf(k, n, p0);
allp = binopdf(0:n, n, p0);
p = sum(allp(allp <= pk));
p = min(max(p, 0), 1);

end

function s = pstr(p)

if isempty(p) || ~isfinite(p)
    s = 'n/a';
elseif p < 1e-3
    s = sprintf('%.4e', p);
else
    s = sprintf('%.5g', p);
end

end

function s = local_sem(x)

x = x(:);
x = x(~isnan(x));

if isempty(x)
    s = NaN;
else
    s = std(x) ./ sqrt(numel(x));
end

end

function [m, e] = mean_and_error(x, errType)

x = x(:);
x = x(isfinite(x));

m = mean(x, 'omitnan');

if isempty(x) || numel(x) < 2
    e = nan;
    return;
end

switch lower(errType)
    case 'std'
        e = std(x, 'omitnan');

    case 'ci95'
        e = 1.96 * std(x, 'omitnan') / sqrt(numel(x));

    otherwise
        e = std(x, 'omitnan') / sqrt(numel(x));
end

end

function out = one_sample_signflip_null(x, nNull)
% One-sample sign-flip null test against 0.
%
% p_high tests mean(x) > 0
% p_low  tests mean(x) < 0
% p_two  tests mean(x) ~= 0

x = x(:);
x = x(isfinite(x));

obsMean = mean(x, 'omitnan');

nullMean = nan(nNull,1);
n = numel(x);

for iNull = 1:nNull
    flip = (rand(n,1) > 0.5)*2 - 1;
    nullMean(iNull) = mean(x .* flip, 'omitnan');
end

p_high = (sum(nullMean >= obsMean)+1)/(nNull+1);
p_low  = (sum(nullMean <= obsMean)+1)/(nNull+1);
p_two  = (sum(abs(nullMean) >= abs(obsMean))+1)/(nNull+1);

out = struct();
out.test = 'one-sample sign-flip null';
out.n = n;
out.nNull = nNull;
out.obsMean = obsMean;
out.nullMean = nullMean;
out.p_high = p_high;
out.p_low = p_low;
out.p_two = p_two;
out.nullCI95 = prctile(nullMean, [2.5 97.5]);
out.mean = obsMean;
out.median = median(x, 'omitnan');

end

function out = session_level_signflip(x,sessNames,nNull)
% Average orientation cases within session before the sign-flip test.
x = x(:);
sessNames = sessNames(:);
good = isfinite(x) & ~cellfun(@isempty,sessNames);
x = x(good);
sessNames = sessNames(good);
uSess = unique(sessNames,'stable');
xSession = nan(numel(uSess),1);
for iSess = 1:numel(uSess)
    xSession(iSess) = mean(x(strcmp(sessNames,uSess{iSess})),'omitnan');
end
out = one_sample_signflip_null(xSession,nNull);
out.analysisUnit = 'session';
out.sessionNames = uSess;
out.sessionValues = xSession;
end

function session_avg = average_session_repeats_1D(session_all)

if isempty(session_all)
    session_avg = struct([]);
    return;
end

caseLabels = {session_all.caseLabel};
uCases = unique(caseLabels, 'stable');

session_avg = struct([]);

scalarFields = { ...
    'isDCS_no', 'isDCS_op', ...
    'tC_no', 'tC_op', ...
    'span_no', 'span_op', ...
    'dD_no', 'dD_op', ...
    'dS_no', 'dS_op', ...
    'centerErr_no', 'centerErr_op', ...
    'cosDCS_no', 'cosDCS_op', ...
    'shiftD_toCno', 'shiftS_toCno', 'shiftC_toCno', ...
    'asym_no', 'asym_op', ...
    'signedD_no', 'signedD_op', ...
    'signedS_no', 'signedS_op', ...
    'fracNovelOffManifold', 'nPC_used'};

vectorFields = { ...
    'zS_no', 'zC_no', 'zD_no', ...
    'zS_op', 'zC_op', 'zD_op'};

for iCase = 1:numel(uCases)

    idx = strcmp(caseLabels, uCases{iCase});
    ss = session_all(idx);

    session_avg(iCase).sessPath = ss(1).sessPath;
    session_avg(iCase).sessName = ss(1).sessName;
    session_avg(iCase).ori = ss(1).ori;
    session_avg(iCase).caseLabel = ss(1).caseLabel;

    session_avg(iCase).nRepeatsUsed = numel(ss);

    for iF = 1:numel(scalarFields)
        f = scalarFields{iF};

        if isfield(ss, f)
            vals = arrayfun(@(x) x.(f), ss);

            if islogical(vals)
                session_avg(iCase).(f) = mean(vals) >= 0.5;
                session_avg(iCase).([f '_frac']) = mean(vals);
            else
                session_avg(iCase).(f) = mean(vals, 'omitnan');
                session_avg(iCase).([f '_stdAcrossRepeats']) = std(vals, 'omitnan');
            end
        end
    end

    for iF = 1:numel(vectorFields)
        f = vectorFields{iF};

        if isfield(ss, f)
            Z = nan(1, numel(ss));

            for ir = 1:numel(ss)
                z = ss(ir).(f);
                z = z(:);

                if ~isempty(z)
                    Z(:,ir) = z(1);
                end
            end

            session_avg(iCase).(f) = mean(Z, 2, 'omitnan');
        end
    end

    if isfield(ss, 'U_td')
        session_avg(iCase).U_td = ss(1).U_td;
    end

    if isfield(ss, 'Vstim')
        session_avg(iCase).Vstim = ss(1).Vstim;
    end

    if isfield(ss, 'vNovel')
        session_avg(iCase).vNovel = ss(1).vNovel;
        session_avg(iCase).vNovel_off = ss(1).vNovel_off;
    end

    if isfield(ss, 'nTrials')
        nNames = fieldnames(ss(1).nTrials);
        nTrialsAvg = struct();

        for in = 1:numel(nNames)
            vals = arrayfun(@(x) x.nTrials.(nNames{in}), ss);
            nTrialsAvg.(nNames{in}) = mean(vals, 'omitnan');
        end

        session_avg(iCase).nTrials = nTrialsAvg;
    end
end

end

function S = append_struct_safe(S, sNew)
% Append scalar struct sNew to struct array S, allowing field mismatches.
% Missing fields are filled with [].

if isempty(S)
    S = sNew;
    return;
end

oldFields = fieldnames(S);
newFields = fieldnames(sNew);

allFields = unique([oldFields; newFields], 'stable');

% Add missing fields to existing struct array
for iF = 1:numel(allFields)
    f = allFields{iF};

    if ~isfield(S, f)
        for i = 1:numel(S)
            S(i).(f) = [];
        end
    end

    if ~isfield(sNew, f)
        sNew.(f) = [];
    end
end

% Reorder fields consistently
S = orderfields(S, allFields);
sNew = orderfields(sNew, allFields);

S(end+1) = sNew;

end


function [summary, fh] = summarize_and_plot_closeToOpposite_1D(session, prm, fig_base_path, prefix, titleName)
% summarize_and_plot_closeToOpposite_1D
%
% Plot normalized distance to the opposite no-opto endpoint:
%
%   D panel:
%       baseline = |D - S| / |D - S| = 1
%       opto     = |Dopto - S| / |D - S|
%
%   S panel:
%       baseline = |S - D| / |D - S| = 1
%       opto     = |Sopto - D| / |D - S|
%
% Interpretation:
%   opto < 1 : opto moved closer to the opposite no-opto endpoint
%   opto = 1 : no change
%   opto > 1 : opto moved farther away
%   opto = 0 : opto reached the opposite endpoint

nKeep = numel(session);

fprintf('\n%s close-to-opposite summary: kept %d cases from %d sessions.\n', ...
    titleName, nKeep, numel(unique({session.sessName})));

% -------------------------------------------------------------------------
% Same normalized coordinates as summarize_and_plot_1D
% -------------------------------------------------------------------------
zS_no_1 = arrayfun(@(s)s.zS_no(1) - s.zC_no(1), session)';
zD_no_1 = arrayfun(@(s)s.zD_no(1) - s.zC_no(1), session)';

% Opto values relative to no-opto C.
zS_op_2 = arrayfun(@(s)s.zS_op(1) - s.zC_no(1), session)';
zD_op_2 = arrayfun(@(s)s.zD_op(1) - s.zC_no(1), session)';

% Normalize by no-opto D-S span.
sd_no_1 = abs(zD_no_1 - zS_no_1);

bad = sd_no_1 < eps | isnan(sd_no_1) | ...
    ~isfinite(zS_no_1) | ~isfinite(zD_no_1) | ...
    ~isfinite(zS_op_2) | ~isfinite(zD_op_2);

valid = ~bad;

zS_no_1 = zS_no_1(valid) ./ sd_no_1(valid);
zD_no_1 = zD_no_1(valid) ./ sd_no_1(valid);

zS_op_2 = zS_op_2(valid) ./ sd_no_1(valid);
zD_op_2 = zD_op_2(valid) ./ sd_no_1(valid);

validCaseLabels = {session(valid).caseLabel};
validSessNames  = {session(valid).sessName};
validOriLabels   = {session(valid).ori};

nPlot = numel(zD_no_1);

% -------------------------------------------------------------------------
% Distance to opposite no-opto endpoint
% -------------------------------------------------------------------------
D_no_dist_to_S = abs(zD_no_1 - zS_no_1);      % should be 1
D_op_dist_to_S = abs(zD_op_2 - zS_no_1);

S_no_dist_to_D = abs(zS_no_1 - zD_no_1);      % should be 1
S_op_dist_to_D = abs(zS_op_2 - zD_no_1);

% Since coordinates are already normalized by |D-S|, these are normalized.
D_no_normDistToS = D_no_dist_to_S;
D_op_normDistToS = D_op_dist_to_S;

S_no_normDistToD = S_no_dist_to_D;
S_op_normDistToD = S_op_dist_to_D;

% Fractional reduction toward the opposite endpoint.
D_closeToS_frac = (D_no_normDistToS - D_op_normDistToS) ./ max(D_no_normDistToS, eps);
S_closeToD_frac = (S_no_normDistToD - S_op_normDistToD) ./ max(S_no_normDistToD, eps);

% Difference tests: opto distance < baseline distance.
D_normDistDiff = D_op_normDistToS - D_no_normDistToS;
S_normDistDiff = S_op_normDistToD - S_no_normDistToD;

null_D_closeToS = session_level_signflip(D_normDistDiff,validSessNames,prm.nNull);
null_S_closeToD = session_level_signflip(S_normDistDiff,validSessNames,prm.nNull);

null_D_frac = session_level_signflip(D_closeToS_frac,validSessNames,prm.nNull);
null_S_frac = session_level_signflip(S_closeToD_frac,validSessNames,prm.nNull);

% -------------------------------------------------------------------------
% Summary
% -------------------------------------------------------------------------
summary = struct();

summary.nCasesInput = nKeep;
summary.nCasesPlot = nPlot;
summary.nSessions = numel(unique(validSessNames));
summary.nOri45 = sum(strcmp(validOriLabels, '45'));
summary.nOri135 = sum(strcmp(validOriLabels, '135'));

summary.caseLabel = validCaseLabels(:);
summary.sessName = validSessNames(:);
summary.ori = validOriLabels(:);

summary.zD_no_1 = zD_no_1;
summary.zD_op_2 = zD_op_2;
summary.zS_no_1 = zS_no_1;
summary.zS_op_2 = zS_op_2;

summary.D_no_normDistToS = D_no_normDistToS;
summary.D_op_normDistToS = D_op_normDistToS;

summary.S_no_normDistToD = S_no_normDistToD;
summary.S_op_normDistToD = S_op_normDistToD;

summary.D_closeToS_frac = D_closeToS_frac;
summary.S_closeToD_frac = S_closeToD_frac;

summary.D_normDistDiff = D_normDistDiff;
summary.S_normDistDiff = S_normDistDiff;

summary.D_closeToS_null = null_D_closeToS;
summary.S_closeToD_null = null_S_closeToD;

summary.D_closeToS_frac_null = null_D_frac;
summary.S_closeToD_frac_null = null_S_frac;

summary.D_closeToS_test = one_sample_test(D_normDistDiff, 0);
summary.S_closeToD_test = one_sample_test(S_normDistDiff, 0);

summary.mean_D_no_normDistToS = mean(D_no_normDistToS, 'omitnan');
summary.mean_D_op_normDistToS = mean(D_op_normDistToS, 'omitnan');

summary.mean_S_no_normDistToD = mean(S_no_normDistToD, 'omitnan');
summary.mean_S_op_normDistToD = mean(S_op_normDistToD, 'omitnan');

summary.sem_D_no_normDistToS = local_sem(D_no_normDistToS);
summary.sem_D_op_normDistToS = local_sem(D_op_normDistToS);

summary.sem_S_no_normDistToD = local_sem(S_no_normDistToD);
summary.sem_S_op_normDistToD = local_sem(S_op_normDistToD);

summary.mean_D_closeToS_frac = mean(D_closeToS_frac, 'omitnan');
summary.mean_S_closeToD_frac = mean(S_closeToD_frac, 'omitnan');

% -------------------------------------------------------------------------
% Figure
% -------------------------------------------------------------------------
fh = figure('Color','w', 'Visible', prm.visible, 'Position', [100 80 600 300]);
tiledlayout(1,2, 'TileSpacing', 'compact', 'Padding', 'compact');

col_S  = [ 20/255, 180/255, 220/255 ];
col_D  = [236/255, 29/255, 127/255];
col_So =  [1.0 0.5 0];
col_Do = [1.0 0.5 0];


% -------------------------------------------------------------------------
% Panel 1: original no-opto D/S geometry relative to C
% -------------------------------------------------------------------------
null_D_vs_C = session_level_signflip(zD_no_1,validSessNames,prm.nNull);
null_S_vs_C = session_level_signflip(zS_no_1,validSessNames,prm.nNull);

summary.panel1_D_vs_C_null = null_D_vs_C;
summary.panel1_S_vs_C_null = null_S_vs_C;

nexttile(1); hold on;
title(titleName);
ylabel('Projection relative to C');
yline(0, 'k--');

jit = (rand(nPlot,1)-0.5) / 10;
x0 = 1 + jit;

scatter(x0, zD_no_1, 50, ...
    'MarkerFaceColor', col_D, ...
    'MarkerEdgeColor', 'none');

scatter(x0+1, zS_no_1, 50, ...
    'MarkerFaceColor', col_S, ...
    'MarkerEdgeColor', 'none');

[mD, eD] = mean_and_error(zD_no_1, 'sem');
[mS, eS] = mean_and_error(zS_no_1, 'sem');

errorbar(1, mD, eD, 'ko', ...
    'MarkerFaceColor', 'k', ...
    'LineWidth', 2, ...
    'CapSize', 12);

errorbar(2, mS, eS, 'ko', ...
    'MarkerFaceColor', 'k', ...
    'LineWidth', 2, ...
    'CapSize', 12);

yl = ylim;
yrange = yl(2) - yl(1);

text(1, yl(2) - 0.08*yrange, ...
    sprintf('D>C: p=%s', pstr(null_D_vs_C.p_high)), ...
    'HorizontalAlignment','center', ...
    'FontWeight','bold', ...
    'Color', col_D);

text(2, yl(2) - 0.08*yrange, ...
    sprintf('S<C: p=%s', pstr(null_S_vs_C.p_low)), ...
    'HorizontalAlignment','center', ...
    'FontWeight','bold', ...
    'Color', col_S);

set(gca, 'XTick', 1:2, 'XTickLabel', {'D','S'});
xlim([0.5,2.5]);
box off;

% -------------------------------------------------------------------------
% Panel 2: D and Dopto distance to no-opto S
% -------------------------------------------------------------------------
axFig4SourceC=nexttile(2); hold on;
set(axFig4SourceC,'Tag','Fig4_source_C');

jit = (rand(nPlot,1)-0.5) / 10;
x0 = 1 + jit*0;

for ii = 1:nPlot
    if isfinite(D_no_normDistToS(ii)) && isfinite(D_op_normDistToS(ii))
        plot([x0(ii), x0(ii)+1], ...
            [D_no_normDistToS(ii)-0.5, D_op_normDistToS(ii)-0.5], '-', ...
            'Color', [0.7 0.7 0.7], ...
            'LineWidth', 0.8);
    end
end

% scatter(x0, D_no_normDistToS, 50, ...
%     'MarkerFaceColor', col_D, ...
%     'MarkerEdgeColor', 'none');

scatter(x0+1, D_op_normDistToS-0.5, 50, ...
    'MarkerFaceColor', col_Do, ...
    'MarkerEdgeColor', 'none');

[mDno, eDno] = mean_and_error(D_no_normDistToS, 'sem');
[mDop, eDop] = mean_and_error(D_op_normDistToS, 'sem');
plot([1 2], [mDno-0.5 mDop-0.5], '-',  'Color', [0,0,0],   'LineWidth', 2);

scatter(1, D_no_normDistToS(1)-0.5, 70, 'MarkerFaceColor', col_D,  'MarkerEdgeColor', 'k');
scatter(2, mDop-0.5, 70, 'MarkerFaceColor', col_Do,  'MarkerEdgeColor', 'k');


% errorbar(1, mDno, eDno, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);
%
% errorbar(2, mDop, eDop, 'ko', ...
%     'MarkerFaceColor', 'k', ...
%     'LineWidth', 1, ...
%     'CapSize', 12);

yline(0.5, 'k--', 'LineWidth', 1);
yline(-0.5, 'k--', 'LineWidth', 1);

yline(0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);

ylabel('Normalized distance to no-opto S');
title('D moves toward S');

% set(gca, 'XTick', 1:2, 'XTickLabel', {'D','D_{opto}'});
% xlim([0.5 2.5]);
% box off;
%
% yl = ylim;
% yrange = yl(2) - yl(1);
%
% text(1.5, yl(2) - 0.08*yrange, ...
%     sprintf('|D_{opto}-S|<|D-S|: p=%s', pstr(null_D_closeToS.p_low)), ...
%     'HorizontalAlignment', 'center', ...
%     'FontWeight', 'bold');

% -------------------------------------------------------------------------
% Panel 3: S and Sopto distance to no-opto D
% -------------------------------------------------------------------------
% nexttile(3); hold on;

jit = (rand(nPlot,1)-0.5) / 10;
x0 = 3 + jit*0;

for ii = 1:nPlot
    if isfinite(S_no_normDistToD(ii)) && isfinite(S_op_normDistToD(ii))
        plot([x0(ii), x0(ii)+1], ...
            [0.5-S_no_normDistToD(ii), 0.5-S_op_normDistToD(ii)], '-', ...
            'Color', [0.7 0.7 0.7], ...
            'LineWidth', 0.8);
    end
end
%
scatter(x0+1, 0.5-S_op_normDistToD, 50, ...
    'MarkerFaceColor', col_So, ...
    'MarkerEdgeColor', 'none');

% scatter(x0+1, S_no_normDistToD-1, 50, ...
%     'MarkerFaceColor', col_S, ...
%     'MarkerEdgeColor', 'none');

[mSno, eSno] = mean_and_error(S_no_normDistToD, 'sem');
[mSop, eSop] = mean_and_error(S_op_normDistToD, 'sem');

% errorbar(1, mSno, eSno, 'ko', ...
%     'MarkerFaceColor', 'w', ...
%     'LineWidth', 2, ...
%     'CapSize', 12);

% errorbar(2, mSop, eSop, 'ko', ...
%     'MarkerFaceColor', 'k', ...
%     'LineWidth', 1, ...
%     'CapSize', 12);
plot([3 4], [0.5-mSno 0.5-mSop ], '-',  'Color', [0,0,0],   'LineWidth', 2);

scatter(4, 0.5-mSop, 70, 'MarkerFaceColor', col_So,  'MarkerEdgeColor', 'k');
scatter(3, 0.5-S_no_normDistToD(1), 70, 'MarkerFaceColor', col_S,  'MarkerEdgeColor', 'k');

yline(0, 'k--', 'LineWidth', 1);


ylabel('Normalized distance to SD');
title('topdown effect on SD distance');

set(gca, 'XTick', 1:4, 'XTickLabel', {'D','D_{opto}','S','S_{opto}'});
xlim([0.5 4.5]);
box off;
title(sprintf('D_{opto} toward S: p=%s; S_{opto} toward D: p=%s', ...
    pstr(null_D_closeToS.p_low),pstr(null_S_closeToD.p_low)));
set(gca,'TickDir','out');
%
% yl = ylim;
% yrange = yl(2) - yl(1);
%
% text(1.5, yl(2) - 0.08*yrange, ...
%     sprintf('|S_{opto}-D|<|S-D|: p=%s', pstr(null_S_closeToD.p_low)), ...
%     'HorizontalAlignment', 'center', ...
%     'FontWeight', 'bold');

% sgtitle(sprintf('%s: no-opto D-C-S geometry and opto compression | repeats = %d | null = %d', ...
%     titleName, prm.nRepeats, prm.nNull), ...
%     'FontWeight', 'bold');

% Retain exact existing tests for the manuscript statistics printout.
statisticsReport=Fig4_C_statistics(summary);
set(axFig4SourceC,'UserData',struct('statisticsReport',statisticsReport));

% -------------------------------------------------------------------------
% Save
% -------------------------------------------------------------------------
if prm.saveFig
    fbase = fullfile(fig_base_path, ...
        sprintf('%s_DCS_normDistToOpposite_pair_rep%d_null%d', prefix, prm.nRepeats, prm.nNull));

    saveas(fh, [fbase '.png']);
    print(fh, [fbase '.pdf'], '-dpdf', '-r600');

    savefig(fh,fullfile(fig_base_path,'Fig4_source_C.fig'));
    save(fullfile(fig_base_path,'Fig4_source_C_statistics.mat'),'statisticsReport');
    summary.fig_DCS_normDistToOpposite_pair_png = [fbase '.png'];
    summary.fig_DCS_normDistToOpposite_pair_pdf = [fbase '.pdf'];
end
end
