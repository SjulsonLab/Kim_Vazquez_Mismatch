function stimulusDim = estimate_stimDim_v1(eventID, cell_spikes, ...
    isnumcontrolled, isOneVectorOut, isincludeopto)
% Estimate the stimulus-defined population subspace from no-opto control trials.
% All conditions use the same normalization fitted to the selected controls.
% With eight centered stimulus centroids, the maximum rank is seven.

% arguments
%     eventID struct
%     cell_spikes double
%     isnumcontrolled (1,1) double
%     isOneVectorOut (1,1) double {mustBeMember(isOneVectorOut,[0 1])}
%     isincludeopto (1,1) double {mustBeMember(isincludeopto,[0 1])}
% end

%assert(size(cell_spikes,1) == numel(eventID.stimID), ...
 %   'cell_spikes rows must match the number of events.');

row = extract_row_MMNcondition_block(eventID, isnumcontrolled, 1);

%% Select balanced no-opto control trials (original block convention)
controlIdx = [];
for ij = 1:3
    for jj = 1:8
        candidateIdx = find(eventID.blocktype == 0 & eventID.opto == 0 & ...
            eventID.stimID == jj & eventID.blockID == ij*3 & ...
            eventID.trialNinBlock > 0);
        nSelect = min(40, numel(candidateIdx));
        if nSelect > 0
            controlIdx = [controlIdx; ... %#ok<AGROW>
                candidateIdx(randperm(numel(candidateIdx), nSelect))];
        end
    end
end
controlIdx = sort(controlIdx);
assert(~isempty(controlIdx), 'No eligible no-opto control trials were found.');

controlStimID = eventID.stimID(controlIdx);
controlStimID = controlStimID(:);
uniqueStim = unique(controlStimID(:))';
assert(numel(uniqueStim) >= 2, ...
    'At least two control stimuli are required to define the subspace.');

%% Fit one normalization using control trials only
spkControl = cell_spikes(controlIdx,:);
controlMean = mean(spkControl, 1, 'omitnan');
controlSD = std(spkControl, 1, 1, 'omitnan');
invalidNeuron = ~isfinite(controlMean) | ~isfinite(controlSD) | controlSD <= eps;
controlMean(invalidNeuron) = 0;
controlSD(invalidNeuron) = 1;

normalizeWithControl = @(x) (x - controlMean) ./ controlSD;
Zcontrol = normalizeWithControl(spkControl);
Zcontrol(:,invalidNeuron) = 0;
if isOneVectorOut
    Zcontrol = Zcontrol - mean(Zcontrol, 2, 'omitnan');
end

%% SVD of control-stimulus centroids
meanV = nan(numel(uniqueStim), size(cell_spikes,2));
for ii = 1:numel(uniqueStim)
    meanV(ii,:) = mean(Zcontrol(controlStimID == uniqueStim(ii),:), ...
        1, 'omitnan');
end

manifoldCenter = mean(meanV, 1, 'omitnan');
Xstim = meanV - manifoldCenter;
Xstim(:,invalidNeuron) = 0;
[uFull, sFull, vFull] = svd(Xstim, 'econ');
singularValues = diag(sFull);
assert(~isempty(singularValues) && singularValues(1) > 0, ...
    'The control centroids contain no nonzero stimulus dimension.');

rankTolerance = max(size(Xstim)) * eps(singularValues(1));
stimRank = sum(singularValues > rankTolerance);
u_stim = uFull(:,1:stimRank);
s_stim = sFull(1:stimRank,1:stimRank);
v_stim = vFull(:,1:stimRank);

%% Combine conditions
spikesCombined = [cell_spikes(controlIdx,:); ...
    cell_spikes(row.d2,:); cell_spikes(row.d6,:); ...
    cell_spikes(row.s2,:); cell_spikes(row.s6,:)];
conditionID = [eventID.stimID(controlIdx(:)); ...
    -eventID.stimID(row.d2(:)); -eventID.stimID(row.d6(:)); ...
    10*eventID.stimID(row.s2(:)); 10*eventID.stimID(row.s6(:))];
conditionID = conditionID(:);
trialIndex = [controlIdx(:); row.d2(:); row.d6(:); row.s2(:); row.s6(:)];

if isincludeopto
    spikesCombined = [spikesCombined; ...
        cell_spikes(row.do2,:); cell_spikes(row.do6,:); ...
        cell_spikes(row.so2,:); cell_spikes(row.so6,:); ...
        cell_spikes(row.co2,:); cell_spikes(row.co6,:)];
    conditionID = [conditionID; ...
        -eventID.stimID(row.do2(:))-1; -eventID.stimID(row.do6(:))-1; ...
        10*eventID.stimID(row.so2(:))+1; 10*eventID.stimID(row.so6(:))+1; ...
        eventID.stimID(row.co2(:))/10; eventID.stimID(row.co6(:))/10];
    conditionID = conditionID(:);
    trialIndex = [trialIndex; row.do2(:); row.do6(:); row.so2(:); ...
        row.so6(:); row.co2(:); row.co6(:)];
end

assert(size(spikesCombined,1) == numel(conditionID) && ...
    numel(conditionID) == numel(trialIndex), ...
    'Mismatch among responses, condition labels, and trial indices.');

%% Apply the control-fitted transform to every condition
Zcombined = normalizeWithControl(spikesCombined);
Zall = normalizeWithControl(cell_spikes);
Zcombined(:,invalidNeuron) = 0;
Zall(:,invalidNeuron) = 0;
if isOneVectorOut
    Zcombined = Zcombined - mean(Zcombined, 2, 'omitnan');
    Zall = Zall - mean(Zall, 2, 'omitnan');
end
Zcombined = Zcombined - manifoldCenter;
Zall = Zall - manifoldCenter;

stim_proj_trial = Zcombined * v_stim;
stim_proj_alltrial = Zall * v_stim;

uniqueCondition = unique(conditionID);
stim_proj_mean = nan(numel(uniqueCondition), stimRank);
for ii = 1:numel(uniqueCondition)
    stim_proj_mean(ii,:) = mean( ...
        stim_proj_trial(conditionID == uniqueCondition(ii),:), 1, 'omitnan');
end

%% Store outputs; original field names are retained
[sortedTrialIndex, order] = sort(trialIndex);
stimulusDim.mean_stimID = uniqueCondition;
stimulusDim.stim_proj_mean = stim_proj_mean;
stimulusDim.stimID = conditionID(order);
stimulusDim.stim_proj_trial = stim_proj_trial(order,:);
stimulusDim.trialindex = sortedTrialIndex;
stimulusDim.stim_proj_alltrial = stim_proj_alltrial;
stimulusDim.v_stim = v_stim;
stimulusDim.u_stim = u_stim;
stimulusDim.s_stim = diag(s_stim);

% New fields document the fitted transformation and valid rank.
stimulusDim.controlMean = controlMean;
stimulusDim.controlSD = controlSD;
stimulusDim.manifoldCenter = manifoldCenter;
stimulusDim.invalidNeuron = invalidNeuron;
stimulusDim.controlTrialIndex = controlIdx;
stimulusDim.controlStimID = controlStimID;
stimulusDim.controlStimuli = uniqueStim;
stimulusDim.meanControlResponse = meanV;
stimulusDim.rank = stimRank;
stimulusDim.rankTolerance = rankTolerance;
stimulusDim.maxStimulusRank = numel(uniqueStim) - 1;
stimulusDim.isOneVectorOut = logical(isOneVectorOut);

end
