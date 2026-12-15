function row = extract_row_MMNcondition_block(eventID, isnumcontrolled, issorted, numInControl, numTrials)
% Balanced index extractor for MMN/control.
% When isnumcontrolled==1, selects the SAME number of trials PER BLOCK
%   for each condition (s2,d2,c2,s6,d6,c6 and opto variants),
%   and also balances the pooled control index row.c per (block × stim).
%
% Args:
%   eventID: struct with fields
%       blocktype (0=control, >0=MMN), stimID, deviant, opto, blockID,
%       [optional] trialNinBlock
%   isnumcontrolled: 0/1 (default 0). If 1, per-block balancing is applied.
%   issorted: 0/1 (default 0). If 1, sort the output indices.
%   numInControl: target per (control block × stim) for row.c (default 40).
%                 If empty, use min available across blocks for each stim.
%   numTrials:    target per (MMN/control block × condition) for s2,d2,c2,s6,d6,c6 and opto variants.
%                 If empty, use min available across blocks for that condition.

% -------- defaults --------
if nargin < 2 || isempty(isnumcontrolled), isnumcontrolled = 0; end
if nargin < 3 || isempty(issorted),        issorted        = 0; end
if nargin < 4 || isempty(numInControl),    numInControl    = 40; end
if nargin < 5,                              numTrials       = 40; end

% convenience handles
haveTrialN = isfield(eventID,'trialNinBlock');
blk  = eventID.blockID(:);
bt   = eventID.blocktype(:);
st   = eventID.stimID(:);
dv   = eventID.deviant(:);
op   = eventID.opto(:);

% -------- raw (unbalanced) indices --------
row.s2 = find(bt > 0 & st==2 & op==0 & dv==0);
row.d2 = find(bt > 0 & st==2 & op==0 & dv==1);
row.c2 = find(bt == 0 & st==2 & op==0);
row.s6 = find(bt > 0 & st==6 & op==0 & dv==0);
row.d6 = find(bt > 0 & st==6 & op==0 & dv==1);
row.c6 = find(bt == 0 & st==6 & op==0);

row.do2 = find(bt > 0 & st==2 & op==1 & dv==1);
row.so2 = find(bt > 0 & st==2 & op==1 & dv==0);
row.do6 = find(bt > 0 & st==6 & op==1 & dv==1);
row.so6 = find(bt > 0 & st==6 & op==1 & dv==0);
row.co2 = find(bt == 0 & st==2 & op==1);
row.co6 = find(bt == 0 & st==6 & op==1);

% pooled control (all stims, no opto)
row.c  = find(bt == 0 & op==0);

if isnumcontrolled == 1
    % ===== balance single-stim conditions per block =====
    condNames = {'s2','d2','c2','s6','d6','c6','do2','so2','do6','so6','co2','co6'};
    for ci = 1:numel(condNames)
        nm = condNames{ci};
        row.(nm) = pick_equal_per_block(row.(nm), numTrials, blk);
    end

    % ===== rebuild pooled control row.c equally per (block × stim) =====
    % preserve your "late vs early control" cut using start_numInControl
    if numInControl==40
        start_numInControl = 0;
    else
        start_numInControl = 30;
    end

    ctrlBlocks = unique(blk(bt==0));
    row.c = [];
    for jj = 1:8  % stim 1..8
        % collect per-block candidate indices for this stim
        perBlockIdx = cell(numel(ctrlBlocks),1);
        perBlockN   = zeros(numel(ctrlBlocks),1);
        for bi = 1:numel(ctrlBlocks)
            bb = ctrlBlocks(bi);
            mask = (bt==0) & (op==0) & (st==jj) & (blk==bb);
            if haveTrialN
                mask = mask & (eventID.trialNinBlock(:) > start_numInControl);
            end
            idx = find(mask);
            perBlockIdx{bi} = idx;
            perBlockN(bi)   = numel(idx);
        end
        if any(perBlockN>0)
            k = min(perBlockN(perBlockN>0));
            if ~isempty(numInControl) && isscalar(numInControl) && ~isnan(numInControl)
                k = min(k, numInControl);
            end
            if k > 0
                for bi = 1:numel(ctrlBlocks)
                    ids = perBlockIdx{bi};
                    if numel(ids) >= k
                        rp  = randperm(numel(ids), k);
                        row.c = [row.c; ids(rp)]; %#ok<AGROW>
                    else
                        % not enough: take all available from that block
                        row.c = [row.c; ids(:)];  %#ok<AGROW>
                    end
                end
            end
        end
    end
end

% -------- optional sorting --------
if issorted==1
    flds = fieldnames(row);
    for i = 1:numel(flds)
        row.(flds{i}) = sort(row.(flds{i}));
    end
else
    % Keep at least row.c sorted like before
    row.c = sort(row.c);
end
end

% ========= subfunctions (must be after the main function) =========
function out = pick_equal_per_block(idxAll, nTarget, blk)
% idxAll: indices for a single condition across many blocks
if isempty(idxAll), out = idxAll; return; end
b = blk(idxAll);
uB = unique(b(:));
% counts per block (only those with >0)
counts = arrayfun(@(bb) sum(b==bb), uB);
pos = counts>0;
if ~any(pos), out = []; return; end
if isempty(nTarget) || ~isscalar(nTarget) || isnan(nTarget)
    k = min(counts(pos));
else
    k = min(nTarget, min(counts(pos)));
end
if isempty(k) || k==0, out = []; return; end
parts = cell(numel(uB),1);
for ii = 1:numel(uB)
    ids = idxAll(b==uB(ii));
    if numel(ids) >= k
        rp  = randperm(numel(ids), k);
        parts{ii} = ids(rp);
    else
        % not enough: take all (keeps function robust)
        parts{ii} = ids(:);
    end
end
out = vertcat(parts{:});
end
