function [ax,results] = figure4E(basepath,varargin)
% Plot the paired orientation shifts with and without ACC inhibition (panel E).
% [ax,r] = figure4E(dataRoot) fits the circular decoder from session files.
% Use MATLAB with Statistics and Machine Learning Toolbox and CircStat.
% Pass circularStatsPath when CircStat is not already on the MATLAB path.

if nargin < 1, basepath=[]; end
sessions = figure4_sessions(figure4_data_root(basepath));
p=inputParser;
addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
addParameter(p,'circularStatsPath','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
addParameter(p,'nRepeats',100,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x));
parse(p,varargin{:});
prm=p.Results;
repo=fileparts(mfilename('fullpath'));
oldPath=path; restorePath=onCleanup(@()path(oldPath));
oldRng=rng; restoreRng=onCleanup(@()rng(oldRng));
addpath(fullfile(repo,'helpers'));
if strlength(string(prm.circularStatsPath))>0
    if ~isfolder(prm.circularStatsPath)
        error('Fig4:CircularStats','Cannot find %s.',prm.circularStatsPath);
    end
    addpath(prm.circularStatsPath);
end
if isempty(which('circ_mean')) || isempty(which('circ_corrcc'))
    error('Fig4:CircularStats','Add CircStat to the MATLAB path or pass circularStatsPath.');
end
rng(1,'twister');

twin=[0 0.5];
isSingleUnit=1;
isMUA=1;
nrep=prm.nRepeats;
nsession=numel(sessions);
method='circular';
mode='in';
is2_6include=1;
nPC=7;
nfold=5;
isZscore=1;
isavgPredict=1;
nPC_residual=[];

ctrl_crossval_all.c45.shift_mean         = nan(nrep, nsession);
ctrl_crossval_all.c135.shift_mean        = nan(nrep, nsession);
ctrl_crossval_all.c45.shift_consistency  = nan(nrep, nsession);
ctrl_crossval_all.c135.shift_consistency = nan(nrep, nsession);

c2m1_crossval_all.standard.shift_mean = nan(nrep, nsession);
c2m1_crossval_all.deviant.shift_mean  = nan(nrep, nsession);
c2m2_crossval_all.standard.shift_mean = nan(nrep, nsession);
c2m2_crossval_all.deviant.shift_mean  = nan(nrep, nsession);

c2m1_opto_crossval_all.standard.shift_mean = nan(nrep, nsession);
c2m1_opto_crossval_all.deviant.shift_mean  = nan(nrep, nsession);
c2m2_opto_crossval_all.standard.shift_mean = nan(nrep, nsession);
c2m2_opto_crossval_all.deviant.shift_mean  = nan(nrep, nsession);

N_array = nan(nsession,1);
itot = 0;
Fig4E_sessionNames=cell(nsession,1);

for ses = 1:length(sessions)

    basename = sessions(ses).name;
    session_path = fullfile(sessions(ses).folder,sessions(ses).name);

    % ---------------- basic session QC ----------------
    accfile = fullfile(session_path,'accuracy_orientation.mat');
    if ~exist(accfile,'file'), continue; end
    accuracyQC = load(accfile,'full_accuracy','full_accuracy_r');
    index = mean(accuracyQC.full_accuracy) - mean(accuracyQC.full_accuracy_r(:));
    if index < 0.125, continue; end

    fname = fullfile(session_path,'stim_v2.mat');
    if ~exist(fname,'file'), continue; end
    events=load(fullfile(session_path,'eventID.mat'),'eventID');
    eventID=events.eventID;

    % add trial number within block
    eventID.trialNinBlock = zeros(numel(eventID.blockID),1);
    for ij = 1:max(eventID.blockID)
        tmp = (eventID.blockID == ij);
        cum_tmp = cumsum(tmp);
        eventID.trialNinBlock(tmp) = cum_tmp(tmp);
    end

    [spks,~,~,~] = extract_spikeinfo(session_path,basename,isSingleUnit,isMUA);

    % ---------------- spike count matrix ----------------
    stim_on = eventID.stim_on;
    intervals = [stim_on + twin(1), stim_on + twin(2)];

    temp_cs = cell2mat(cellfun(@(x) histc(x, sort(intervals(:))), ...
        spks.times, 'UniformOutput', false));

    fr = mean(temp_cs(1:2:end,:))' * 2;

    ini_t = min(stim_on);
    fin_t = max(stim_on + 0.5);
    nbins = max(2, round((fin_t - ini_t) / (5*60)));
    bins5min = linspace(ini_t, fin_t, nbins);

    bin5min_spks = cell2mat(cellfun(@(x) histc(x, bins5min), ...
        spks.times, 'UniformOutput', false));

    cells2keep = ...
        ~(sum(bin5min_spks == 0) >= size(bin5min_spks,1)/5) & ...
        fr' > 0.1 & ...
        spks.isCell' == 1;

    cell_spikes = temp_cs(1:2:end, cells2keep);
    ncells = sum(cells2keep);

    if ncells < 50, continue; end
    fprintf('session %d / %d : %s, ncells = %d\n', ses, length(sessions), basename, ncells)

    itot = itot + 1;
    Fig4E_sessionNames{itot}=basename;
    N_array(itot,1) = ncells;

    %% ----------------------------------------------------------------
    % Repetition loop
    % -----------------------------------------------------------------
    for irep = 1:nrep

        results = decode_orientations_inOutStimSubspace_withOpto( ...
            eventID, cell_spikes, method, mode, is2_6include, ...
            nPC, nPC_residual, nfold, 0, isZscore, isavgPredict);

        % ---------------- save outputs ----------------
        if isfield(results,'control_crossval')
            ctrl_crossval_all.c45.shift_mean(irep,itot)         = results.control_crossval.shift_mean45;
            ctrl_crossval_all.c135.shift_mean(irep,itot)        = results.control_crossval.shift_mean135;
            ctrl_crossval_all.c45.shift_consistency(irep,itot)  = results.control_crossval.shift_consistency45;
            ctrl_crossval_all.c135.shift_consistency(irep,itot) = results.control_crossval.shift_consistency135;
        end

        if isfield(results,'c2m1_crossval')
            c2m1_crossval_all.standard.shift_mean(irep,itot) = results.c2m1_crossval.shift_std_mean;
            c2m1_crossval_all.deviant.shift_mean(irep,itot)  = results.c2m1_crossval.shift_dev_mean;
        end

        if isfield(results,'c2m2_crossval')
            c2m2_crossval_all.standard.shift_mean(irep,itot) = results.c2m2_crossval.shift_std_mean;
            c2m2_crossval_all.deviant.shift_mean(irep,itot)  = results.c2m2_crossval.shift_dev_mean;
        end

        if isfield(results,'c2m1_opto_crossval')
            c2m1_opto_crossval_all.standard.shift_mean(irep,itot) = results.c2m1_opto_crossval.shift_std_mean;
            c2m1_opto_crossval_all.deviant.shift_mean(irep,itot)  = results.c2m1_opto_crossval.shift_dev_mean;
        end

        if isfield(results,'c2m2_opto_crossval')
            c2m2_opto_crossval_all.standard.shift_mean(irep,itot) = results.c2m2_opto_crossval.shift_std_mean;
            c2m2_opto_crossval_all.deviant.shift_mean(irep,itot)  = results.c2m2_opto_crossval.shift_dev_mean;
        end
    end
end


if itot==0, error('Fig4:NoSessions','No sessions passed Panel E criteria.'); end
valid_sessions = 1:itot;

ctrl_crossval_all.c45.shift_mean         = ctrl_crossval_all.c45.shift_mean(:,valid_sessions);
ctrl_crossval_all.c135.shift_mean        = ctrl_crossval_all.c135.shift_mean(:,valid_sessions);
ctrl_crossval_all.c45.shift_consistency  = ctrl_crossval_all.c45.shift_consistency(:,valid_sessions);
ctrl_crossval_all.c135.shift_consistency = ctrl_crossval_all.c135.shift_consistency(:,valid_sessions);

c2m1_crossval_all.standard.shift_mean = c2m1_crossval_all.standard.shift_mean(:,valid_sessions);
c2m1_crossval_all.deviant.shift_mean  = c2m1_crossval_all.deviant.shift_mean(:,valid_sessions);
c2m2_crossval_all.standard.shift_mean = c2m2_crossval_all.standard.shift_mean(:,valid_sessions);
c2m2_crossval_all.deviant.shift_mean  = c2m2_crossval_all.deviant.shift_mean(:,valid_sessions);

c2m1_opto_crossval_all.standard.shift_mean = c2m1_opto_crossval_all.standard.shift_mean(:,valid_sessions);
c2m1_opto_crossval_all.deviant.shift_mean  = c2m1_opto_crossval_all.deviant.shift_mean(:,valid_sessions);
c2m2_opto_crossval_all.standard.shift_mean = c2m2_opto_crossval_all.standard.shift_mean(:,valid_sessions);
c2m2_opto_crossval_all.deviant.shift_mean  = c2m2_opto_crossval_all.deviant.shift_mean(:,valid_sessions);

N_array = N_array(valid_sessions);
Fig4E_sessionNames=Fig4E_sessionNames(valid_sessions);

%% ------------------------------------------------------------------------
% Average across repetitions within session
% -------------------------------------------------------------------------
control_crossval.c45.mean_shift  = mean(ctrl_crossval_all.c45.shift_mean, 1, 'omitnan')';
control_crossval.c135.mean_shift = mean(ctrl_crossval_all.c135.shift_mean,1, 'omitnan')';

c2m1_crossval.standard.mean_shift = mean(c2m1_crossval_all.standard.shift_mean,1,'omitnan')';
c2m1_crossval.deviant.mean_shift  = mean(c2m1_crossval_all.deviant.shift_mean,1,'omitnan')';
c2m2_crossval.standard.mean_shift = mean(c2m2_crossval_all.standard.shift_mean,1,'omitnan')';
c2m2_crossval.deviant.mean_shift  = mean(c2m2_crossval_all.deviant.shift_mean,1,'omitnan')';

c2m1_opto_crossval.standard.mean_shift = mean(c2m1_opto_crossval_all.standard.shift_mean,1,'omitnan')';
c2m1_opto_crossval.deviant.mean_shift  = mean(c2m1_opto_crossval_all.deviant.shift_mean,1,'omitnan')';
c2m2_opto_crossval.standard.mean_shift = mean(c2m2_opto_crossval_all.standard.shift_mean,1,'omitnan')';
c2m2_opto_crossval.deviant.mean_shift  = mean(c2m2_opto_crossval_all.deviant.shift_mean,1,'omitnan')';

%% ------------------------------------------------------------------------
% Plot: control vs MMN vs MMN-opto
% -------------------------------------------------------------------------

shift_ctrl45    = control_crossval.c45.mean_shift;
shift_ctrl135   = control_crossval.c135.mean_shift;

shift_mmn1_std  = c2m1_crossval.standard.mean_shift;
shift_mmn1_dev  = c2m1_crossval.deviant.mean_shift;
shift_mmn1o_std = c2m1_opto_crossval.standard.mean_shift;
shift_mmn1o_dev = c2m1_opto_crossval.deviant.mean_shift;

shift_mmn2_std  = c2m2_crossval.standard.mean_shift;
shift_mmn2_dev  = c2m2_crossval.deviant.mean_shift;
shift_mmn2o_std = c2m2_opto_crossval.standard.mean_shift;
shift_mmn2o_dev = c2m2_opto_crossval.deviant.mean_shift;

allShiftMat = [ ...
    shift_ctrl45, shift_ctrl135, ...
    shift_mmn1_std, shift_mmn1_dev, ...
    shift_mmn1o_std, shift_mmn1o_dev, ...
    shift_mmn2_std, shift_mmn2_dev, ...
    shift_mmn2o_std, shift_mmn2o_dev];

labels_all = {'S135','So135','D45','Do45','S45','So45', 'D135','Do135'};

colors_all = [ ...
    0 0 0; ...
     1 0.5 0; ...
    0 0 0; ...
     1 0.5 0; ...
  0 0 0; ...
     1 0.5 0; ...
       0 0 0; ...
     1 0.5 0];


% Retain the original boxplot call before drawing the paired scatter.
figh = figure('Position',[100 100 400 350],'Visible','off'); hold on
closePreview=onCleanup(@()close(figh));

data2plot = [ ...
    %shift_ctrl45; shift_ctrl135; ...
    shift_mmn1_std; shift_mmn1o_std;...
    shift_mmn1_dev; shift_mmn1o_dev; ...
    shift_mmn2_std; shift_mmn2o_std; ...
     shift_mmn2_dev; shift_mmn2o_dev];

 group2plot = [ ...
     %shift_ctrl45*0+1; shift_ctrl135*0+2; ...
     shift_mmn1_std*0+1; shift_mmn1o_std*0+2;...
     shift_mmn1_dev*0+3; shift_mmn1o_dev*0+4; ...
     shift_mmn2_std*0+5; shift_mmn2o_std*0+6; ...
     shift_mmn2_dev*0+7; shift_mmn2o_dev*0+8];

 linecolor = [.9,.9,.9];
 for ij=1:length( shift_mmn1_std)
     plot([1,2], [shift_mmn1_std(ij) shift_mmn1o_std(ij)], 'color', linecolor )
     hold on
     plot([3,4], [shift_mmn1_dev(ij) shift_mmn1o_dev(ij)], 'color',linecolor)
     plot([5,6], [shift_mmn2_std(ij) shift_mmn2o_std(ij)], 'color',linecolor )
     plot([7,8], [shift_mmn2_dev(ij) shift_mmn2o_dev(ij)], 'color', linecolor)
 end
 scatter_onboxplot(data2plot, group2plot, colors_all, figh);

 xlim([0.5 8+0.5]);
xticks(1:size(allShiftMat,2));
xticklabels(labels_all);
ylabel('angular shift (°)');


set(gca,'TickDir','out','FontSize',12);
ylim([-5,45]);
box off
clear closePreview;

figure('Position',[100 100 400 350],'Visible',prm.visible,'Tag','Figure4E'); hold on

linecolor = [.8 .8 .8];
markerSize = 65;
jitterWidth = 0.06;

dataCells = { ...
    shift_mmn1_std,  shift_mmn1o_std, ...
    shift_mmn1_dev,  shift_mmn1o_dev, ...
    shift_mmn2_std,  shift_mmn2o_std, ...
    shift_mmn2_dev,  shift_mmn2o_dev};

if ~exist('colors_all','var') || size(colors_all,1) < numel(dataCells)
    colors_all = lines(numel(dataCells));
end

nGroups = numel(dataCells);

% -------------------------------------------------------------------------
% Make fixed jittered x positions for every point
% -------------------------------------------------------------------------
xCells = cell(size(dataCells));

for ig = 1:nGroups
    y = dataCells{ig}(:);
    xCells{ig} = ig + (rand(size(y)) - 0.5) * jitterWidth;
end

% -------------------------------------------------------------------------
% Paired lines using the same jittered x positions as scatter
% -------------------------------------------------------------------------
pairIdx = [1 2; 3 4; 5 6; 7 8];

for ip = 1:size(pairIdx,1)
    g1 = pairIdx(ip,1);
    g2 = pairIdx(ip,2);

    y1 = dataCells{g1}(:);
    y2 = dataCells{g2}(:);

    x1 = xCells{g1};
    x2 = xCells{g2};

    nPair = min([numel(y1), numel(y2), numel(x1), numel(x2)]);

    for ij = 1:nPair
        if isfinite(y1(ij)) && isfinite(y2(ij))
            plot([x1(ij) x2(ij)], [y1(ij) y2(ij)], '-', ...
                'Color', linecolor, ...
                'LineWidth', 0.8);
        end
    end
end

% -------------------------------------------------------------------------
% Scatter points and mean +/- SEM
% -------------------------------------------------------------------------
for ig = 1:nGroups

    yAll = dataCells{ig}(:);
    xAll = xCells{ig};

    good = isfinite(yAll);
    y = yAll(good);
    x = xAll(good);

    scatter(x, y, markerSize, ...
        'MarkerFaceColor', colors_all(ig,:), ...
        'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.5);

    m = mean(y, 'omitnan');
    e = std(y, 'omitnan') ./ sqrt(sum(isfinite(y)));

    errorbar(ig, m, e, 'ko', ...
        'MarkerFaceColor', 'w', ...
        'LineWidth', 1.5, ...
        'CapSize', 10, ...
        'MarkerSize', 10);
end

% -------------------------------------------------------------------------
% Axes
% -------------------------------------------------------------------------
xlim([0.5 8.5]);
xticks(1:nGroups);
xticklabels(labels_all);
ylabel('angular shift (°)');

ylim([-5,45]);
yline(0,'k--');

set(gca, ...
    'TickDir','out', ...
    'FontSize',12, ...
    'LineWidth',1);

box off;
set(gca,'Tag','Fig4_source_E');
Fig4E_left={shift_ctrl135,shift_ctrl45,shift_ctrl45,shift_ctrl135, ...
    shift_mmn1_std,shift_mmn1_std,shift_mmn2_std,[shift_mmn1_std;shift_mmn2_std], ...
    shift_mmn1_std,shift_mmn1_dev,shift_mmn2_std,shift_mmn2_dev, ...
    [shift_mmn1_std;shift_mmn2_std],[shift_mmn1_dev;shift_mmn2_dev]};
Fig4E_right={shift_mmn1_std,shift_mmn1_dev,shift_mmn2_std,shift_mmn2_dev, ...
    shift_mmn2_std,shift_mmn1_dev,shift_mmn2_dev,[shift_mmn1_dev;shift_mmn2_dev], ...
    shift_mmn1o_std,shift_mmn1o_dev,shift_mmn2o_std,shift_mmn2o_dev, ...
    [shift_mmn1o_std;shift_mmn2o_std],[shift_mmn1o_dev;shift_mmn2o_dev]};
Fig4E_labels={'Ctrl135 vs MMN1 standard','Ctrl45 vs MMN1 deviant', ...
    'Ctrl45 vs MMN2 standard','Ctrl135 vs MMN2 deviant','MMN1 standard vs MMN2 standard', ...
    'MMN1 standard vs MMN1 deviant','MMN2 standard vs MMN2 deviant','Pooled standard vs deviant', ...
    'MMN1 standard no-opto vs opto','MMN1 deviant no-opto vs opto', ...
    'MMN2 standard no-opto vs opto','MMN2 deviant no-opto vs opto', ...
    'Pooled standard no-opto vs opto','Pooled deviant no-opto vs opto'};
Fig4E_units=repmat({'session'},1,14);
Fig4E_units([8 13 14])={'session x MMN block type','session x orientation','session x orientation'};
statisticsReport=struct('table',Fig4_paired_statistics(Fig4E_labels,Fig4E_left,Fig4E_right,Fig4E_units), ...
    'status',"ok",'sourceFunction','fig4_v1_shiftedAngle_opto', ...
    'sessionNames',{Fig4E_sessionNames},'note','Original two-sided paired t-tests; no mouse clustering or multiplicity correction');
ax=gca;
ax.UserData=struct('statisticsReport',statisticsReport);
results=struct();
results.settings=prm;
results.sessionNames=Fig4E_sessionNames;
results.nCells=N_array;
results.shiftBySession=allShiftMat;
results.pairedShifts=horzcat(dataCells{:});
results.pairedShiftLabels=labels_all;
results.statisticsReport=statisticsReport;
end
