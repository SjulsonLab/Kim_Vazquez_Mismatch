function results = Figure1_fromSessions(basepath,outdir,varargin)
% Build Figure 1 with a single call.
% Layout: A (blank for Illustrator), B, C / D, E, F.
% B: MMN model schematic. C: S/C and D/C firing-rate index distributions.
% D: paired session-average S, C, D rates (no cancellation plot).
% E: DD, SSA, MMN positive/negative/zero unit-orientation cases.
% F: actual-minus-shuffled S/D decoding for average activity, full population,
%    MMN-positive, MMN-negative, and an exactly 50/50 mixed population.
%
% Example:
% r = Figure1_fromSessions('/path/to/MMN');
% figure1C('/path/to/MMN');  % Compute rates and plot panel C on its own.
% See also figure1B, figure1D, figure1E, figure1F.
% r = Figure1_fromSessions('/path/to/MMN',[],'recomputeDecoder',true, ...
%     'decoderOptions',{'nrep',10,'nShuffle',100,'useParallel',false});
% By default, use the repository's data folder and save to Figure1_results
% next to this function.
%
% Defaults preserve the original WT (condition 5) analyses, including the
% 0.13 orientation-index filter and FR balancing across control/opto trials.
% FR orientations are averaged within neurons, then neurons within sessions.
% Decoder orientations, folds and repeats are averaged within sessions.
% Panels retain their analysis-specific sessions by default. Set
% matchPanelSessions=true for an optional comparison on shared sessions.
% sessionNames can freeze an explicit shared cohort; missing requested
% sessions cause an error. animalSex records author-provided metadata only.
% Tests use sessions, without modeling repeated sessions within an animal.
% The nested decoder is implemented in decoding/decode_mmn_twoOri_nested.m.
%
% decoderFile='auto' reuses an existing five-condition result if its stored
% settings match. Search order: outdir/Figure1_decoder_condN.mat, then
% basepath/decodeDeviant_equal_pos_neg_mixed_condN.mat. Set recomputeDecoder
% true to force fresh nested decoding. No input/session files are modified.
% Optional prepared input: unitTable (Session, UnitIndex, FR_s2, FR_c2,
% FR_d2, FR_s6, FR_c6, FR_d6; rates in Hz) and decoderData (v3 MAT fields).
% makeFig=false permits analysis/export without creating figures.
% Outputs include unitTable, sessionSummary, decoderSummary, decoderData,
% stats, diagnostics, fig, axes and params. MAT/CSV and PDF/PNG go to outdir.

if nargin < 1
    basepath = [];
end
if nargin < 2
    outdir = [];
end
results = figure1_analyze_sessions('all',basepath,outdir,varargin{:});
end
