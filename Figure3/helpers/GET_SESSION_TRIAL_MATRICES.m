function dat = GET_SESSION_TRIAL_MATRICES(sessPath, timewin, varargin)

p = inputParser;
addParameter(p, 'condition_number', 5, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'index_threshold', 0.125, @(x)isnumeric(x)&&isscalar(x));
addParameter(p, 'minCells', 50, @(x)isnumeric(x)&&isscalar(x));
parse(p, varargin{:});

index_threshold  = p.Results.index_threshold;
minCells         = p.Results.minCells;

isSingleUnit     = 1;
isMUA            = 1;
isnumcontrolled  = 1;
issorted         = 1;

if nargin < 2 || isempty(timewin)
    timewin = [0 0.5];
end

sessPath = char(sessPath);
while ~isempty(sessPath) && (sessPath(end) == filesep || sessPath(end) == '/')
    sessPath(end) = [];
end
[~, basename, ext] = fileparts(sessPath);
basename = [basename ext];
if isempty(basename)
    error('Could not extract session name from sessPath: %s', sessPath);
end

accfile = fullfile(sessPath, 'accuracy_orientation.mat');
if ~exist(accfile, 'file')
    error('Missing accuracy_orientation.mat');
end
S0 = load(accfile);
if ~isfield(S0,'full_accuracy') || ~isfield(S0,'full_accuracy_r')
    error('Missing full_accuracy or full_accuracy_r in accuracy_orientation.mat');
end
index = mean(S0.full_accuracy(:)) - mean(S0.full_accuracy_r(:));
if index < index_threshold
    error('Session failed index threshold: %.4f < %.4f', index, index_threshold);
end

evfile = fullfile(sessPath, 'eventID.mat');
if ~exist(evfile, 'file')
    error('Missing eventID.mat');
end
tmp = load(evfile, 'eventID');
eventID = tmp.eventID;

[spks, ~, ~, ~] = extract_spikeinfo(sessPath, basename, isSingleUnit, isMUA);

stim_on = eventID.stim_on(:);
t0 = stim_on + timewin(1);
t1 = stim_on + timewin(2);

intervals = sort([t0; t1]);
temp_cs = cell2mat(cellfun(@(x) histc(x, intervals), spks.times, 'UniformOutput', false));

cell_spikes_all = temp_cs(1:2:end, :);
fr = mean(cell_spikes_all,1)' ./ diff(timewin);

ini_t = min(stim_on);
fin_t = max(stim_on + timewin(2));
bins5min = ini_t : (5*60) : fin_t;
if numel(bins5min) < 5
    bins5min = linspace(ini_t, fin_t, 10);
end
bin5min_spks = cell2mat(cellfun(@(x) histc(x, bins5min), spks.times, 'UniformOutput', false));

cells2keep = ~(sum(bin5min_spks==0) >= size(bin5min_spks,1)/5) & ...
             fr' > 0.1 & ...
             spks.isCell' == 1;

ncells = sum(cells2keep);
if ncells < minCells
    error('Too few cells after filtering: %d < %d', ncells, minCells);
end

cell_spikes = cell_spikes_all(:, cells2keep);

row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted);

req = {'c2','c6','co2','co6','d2','d6','do2','do6','s2','s6','so2','so6'};
if ~all(isfield(row, req))
    missing = req(~isfield(row, req));
    error('Missing row field(s): %s', strjoin(missing, ', '));
end

dat = struct();

dat.S45_no  = cell_spikes(row.s2 , :)';
dat.C45_no  = cell_spikes(row.c2 , :)';
dat.D45_no  = cell_spikes(row.d2 , :)';

dat.S45_op  = cell_spikes(row.so2, :)';
dat.C45_op  = cell_spikes(row.co2, :)';
dat.D45_op  = cell_spikes(row.do2, :)';

dat.S135_no = cell_spikes(row.s6 , :)';
dat.C135_no = cell_spikes(row.c6 , :)';
dat.D135_no = cell_spikes(row.d6 , :)';

dat.S135_op = cell_spikes(row.so6, :)';
dat.C135_op = cell_spikes(row.co6, :)';
dat.D135_op = cell_spikes(row.do6, :)';

dat.basename = basename;
dat.nCells   = ncells;
dat.timewin  = timewin;
dat.index    = index;
end
