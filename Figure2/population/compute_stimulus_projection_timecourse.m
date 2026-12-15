function stimulusDim = compute_stimulus_projection_timecourse(eventID, spks, cells2keep, stimulusDim, nPC, tvec, tvec_size)
% compute_stimulus_projection_timecourse
% -------------------------------------------------------------------------
% Compute time-resolved projections of neural population activity
% onto the stimulus subspace (defined by stimulusDim.v_stim),
% using 100 ms bins across the stimulation window.
%
% INPUTS:
%   eventID           - struct with fields:
%                         .stimID, .blocktype, etc.  [trials x 1]
%  spks  -
%                         e.g., spike counts or firing rates in each 100 ms bin
%   stimulusDim       - struct from estimate_stimDim() (must contain .v_stim)
%   tvec              - (optional) time bin centers, e.g. 0:0.1:0.5
%
% OUTPUT:
%   stimulusDim (updated) with new field:
%       .stim_proj_time [trials x nPC x timeBins]
%
% Example:
%   stimDim = compute_stimulus_projection_timecourse(eventID, cell_spikes_time, stimDim, 0:0.1:0.5);
%
% Soyoun Kim, Oct 2025
% -------------------------------------------------------------------------

if nargin < 6 || isempty(tvec)
    tvec = -0.1:0.1:0.5; % default 100 ms bins
end
if nargin < 7 || isempty(tvec_size)
    tvec_size = 0.1; % default 100 ms bins
end

t_fin = tvec+tvec_size;
tmp = find(t_fin>0.5);
ntvec = tmp(1)-1;

row_include = stimulusDim.trialindex;
stim_on = eventID.stim_on(row_include);
for jj=1:ntvec
    intervals1 = [stim_on+tvec(jj), stim_on+tvec(jj)+tvec_size];
    tmp = cell2mat(cellfun(@(x) histc(x,sort(intervals1(:))),spks.times,'UniformOutput',false));
    cell_spikes_time(:,:,jj) = tmp(1:2:end,cells2keep);
end


Nt = zscore(cell_spikes_time);
meanNt=[];
uid = [1:8,20,60,-2,-6];
stimID = stimulusDim.stimID;
for ij=1:size( Nt,3)
    for ii=1:length(uid)
        row0 = find(stimID ==uid(ii));
        meanNt(ii,:,ij) = mean(Nt(row0,:, ij));
    end
end


if ~isfield(stimulusDim, 'v_stim')
    error('stimulusDim must contain field .v_stim from estimate_stimDim');
end

v_stim = stimulusDim.v_stim(:, 1:nPC);        % [neurons x nPC]
% all the trials
nTrial = size(Nt,1);
nBin   = size(Nt,3);

% --- Sanity check on dimensions ---
if size(Nt,2) ~= size(v_stim,1)
    error('Neuron dimension mismatch: cell_spikes_time(:,neurons,:) and v_stim(neurons,:) must match.');
end

% --- Project each time bin onto stimulus subspace ---
stim_proj_time = zeros(nTrial, nPC, nBin);
for t = 1:nBin
    X_t = squeeze(Nt(:,:,t));   % [trials x neurons]
    % subtract across-trial mean to center per time bin
    %X_t = X_t - mean(X_t,1);
    stim_proj_time(:,:,t) = X_t * v_stim;    % project into stimulus subspace
end

% --- Store in struct ---
stimulusDim.stim_proj_time = stim_proj_time;
stimulusDim.timeBins       = tvec(:);


%% mean projection
mean_stim_proj_time = zeros(length(uid), nPC, nBin);
for t = 1:nBin
    X_t = squeeze(meanNt(:,:,t));   % [trials x neurons]
    % subtract across-trial mean to center per time bin
    %X_t = X_t - mean(X_t,1);
    mean_stim_proj_time(:,:,t) = X_t * v_stim;    % project into stimulus subspace
end

% --- Store in struct ---
stimulusDim.mean_stim_proj_time = mean_stim_proj_time;
stimulusDim.mean_stimID       =  uid;





disp(['Computed time-course projection for ' num2str(nTrial) ...
    ' trials × ' num2str(nPC) ' PCs × ' num2str(nBin) ' time bins.']);

end
