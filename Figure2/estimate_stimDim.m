function stimulusDim = estimate_stimDim(eventID, cell_spikes, isnumcontrolled, isOneVectorOut, isincludeopto)
% estimate_stimDim
% -------------------------------------------------------------------------
% Estimate the population stimulus coding dimension (2D orientation space)
% using SVD on control trials, then project other conditions into that space.
%
% INPUTS:
%   eventID         - struct with fields: stimID, blockID, blocktype, opto, trialNinBlock, ...
%   cell_spikes     - [trials x neurons] spike counts
%   isnumcontrolled - numeric flag for extract_row_MMNcondition_block()
%   isOneVectorOut  - (1/0) whether to subtract the global mean vector
%   isincludeopto   - (1/0) whether to include optogenetic trials
%
% OUTPUT:
%   stimulusDim struct with:
%       .mean_stimID
%       .stim_proj_mean
%       .stimID
%       .stim_proj_trial
%       .stim_proj_alltrial
%       .v_stim, .u_stim, .s_stim (basis vectors and singular values)
%
% Soyoun Kim
% -------------------------------------------------------------------------

%% --- Initialization ---
ncells = size(cell_spikes,2);
issorted = 1;

% Make sure helper function exists and returns all needed fields
row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted);

% --- Collect control trials across blocks ---
row.c = [];
for ij = 1:3
    for jj = 1:8
        tmp = find(eventID.blocktype==0 & eventID.opto==0 & ...
                   eventID.stimID==jj & eventID.blockID==ij*3 & ...
                   eventID.trialNinBlock > 0);
        if isempty(tmp), continue; end
        nSel = min(40, numel(tmp));        % safe sampling
        row.c = [row.c; tmp(randperm(numel(tmp), nSel))];
    end
end
row.c = sort(row.c);

%% --- Compute control-based mean vectors ---
spkC = cell_spikes(row.c,:);
Nc = zscore(spkC, 1);
stimid_c = eventID.stimID(row.c);
uniqueStim = unique(stimid_c);

meanV = zeros(length(uniqueStim), ncells);
for ii = 1:length(uniqueStim)
    meanV(ii,:) = mean(Nc(stimid_c==uniqueStim(ii),:), 1);
end
nc = unique(uniqueStim);
% --- SVD for stimulus coding space ---
if isOneVectorOut
    %oneV = ones(length(nc), ncells)/ncells;
    oneV = mean(meanV, 2) * ones(1, ncells);   % center per-stimulus mean
    [u_stim, s_stim, v_stim] = svd(zscore(meanV - oneV));
else
    [u_stim, s_stim, v_stim] = svd(zscore(meanV,0,1));
end

%% --- Combine all conditions ---
spkCc  = cell_spikes(row.c,:);
spkCd2 = cell_spikes(row.d2,:);
spkCd6 = cell_spikes(row.d6,:);
spkCs2 = cell_spikes(row.s2,:);
spkCs6 = cell_spikes(row.s6,:);

stimid_cd = [ eventID.stimID(row.c); ...
              eventID.stimID(row.d2)*(-1); ...
              eventID.stimID(row.d6)*(-1); ...
              eventID.stimID(row.s2)*(10); ...
              eventID.stimID(row.s6)*(10) ];

Ncd = zscore([spkCc; spkCd2; spkCd6; spkCs2; spkCs6]);
ncd = [1:8, -2, -6, 20, 60];
numoftrials = [row.c; row.d2; row.d6; row.s2; row.s6];

%% --- Include optogenetic conditions if requested ---
if isincludeopto == 1
    spkCdo2 = cell_spikes(row.do2,:);
    spkCdo6 = cell_spikes(row.do6,:);
    spkCso2 = cell_spikes(row.so2,:);
    spkCso6 = cell_spikes(row.so6,:);
    spkCco2 = cell_spikes(row.co2,:);
    spkCco6 = cell_spikes(row.co6,:);

    stimid_cd = [stimid_cd; ...
        eventID.stimID(row.do2)*(-1)-1; ...
        eventID.stimID(row.do6)*(-1)-1; ...
        eventID.stimID(row.so2)*(10)+1; ...
        eventID.stimID(row.so6)*(10)+1; ...
        eventID.stimID(row.co2)/10; ...
        eventID.stimID(row.co6)/10];

    Ncd = zscore([spkCc; spkCd2; spkCd6; spkCs2; spkCs6; ...
                  spkCdo2; spkCdo6; spkCso2; spkCso6; spkCco2; spkCco6]);

    ncd = [ncd, -3, -7, 21, 61, 0.2, 0.6];
    numoftrials = [numoftrials; row.do2; row.do6; row.so2; row.so6; row.co2; row.co6];
end

assert(size(Ncd,1) == numel(stimid_cd), 'Mismatch between trial counts in Ncd and stimid_cd.');

N_all = zscore(cell_spikes);

%% --- Compute mean projections per condition ---
uniqueNcd = unique(stimid_cd);
meanVcd = zeros(length(uniqueNcd), ncells);
for ii = 1:length(uniqueNcd)
    meanVcd(ii,:) = mean(Ncd(stimid_cd == uniqueNcd(ii),:), 1);
end

stim_proj_mean = meanVcd * v_stim;
stimulusDim.mean_stimID   = uniqueNcd;
stimulusDim.stim_proj_mean = stim_proj_mean;

%% --- Project individual trials ---
stim_proj_trial = Ncd * v_stim;
[~, I] = sort(numoftrials);
stimulusDim.stimID          = stimid_cd(I);
stimulusDim.stim_proj_trial = stim_proj_trial(I,:);
stimulusDim.trialindex = numoftrials(I);

%% --- Project all trials ---
stim_proj_alltrial = N_all * v_stim;
stimulusDim.stim_proj_alltrial = stim_proj_alltrial;

%% --- Store basis info (optional but useful) ---
stimulusDim.v_stim = v_stim;
stimulusDim.u_stim = u_stim;
stimulusDim.s_stim = diag(s_stim);

end
