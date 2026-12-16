# Figure 1

Open the repository root as the current folder in MATLAB. Run the commands below in the Command Window.

## Draw the schematic in panel B

```matlab
addpath(fullfile(pwd, 'Figure1'))
axB = figure1B();
exportgraphics(ancestor(axB, 'figure'), 'Figure1B.pdf', 'ContentType', 'vector');
```

[`figure1B.m`](figure1B.m) draws the model schematic with MATLAB alone. The last line saves it as a PDF in the current folder.

## Generate panels C–F from session files

Use MATLAB with Statistics and Machine Learning Toolbox. Set `dataRoot` to the parent of the `05*` control experiment folder. The session folders are inside that experiment folder.

```matlab
dataRoot = '/path/to/MMN';
[axC, rates] = figure1C(dataRoot);
axD = figure1D(rates);
axE = figure1E(rates);
[axF, decoding] = figure1F(dataRoot);
```

- [`figure1C.m`](figure1C.m) computes firing rates and plots the standard and deviant response-index distributions.
- [`figure1D.m`](figure1D.m) plots paired session-average standard, control, and deviant rates.
- [`figure1E.m`](figure1E.m) plots the positive, negative, and zero response fractions for DD, SSA, and MMN.
- [`figure1F.m`](figure1F.m) runs the nested standard-versus-deviant decoder and plots accuracy above the shuffled baseline. See `decoding.stats.FvsShuffle` for its p-values.

Panels D and E can also take `dataRoot` directly to compute their own rates.

## Save the combined figure

```matlab
r = Figure1_fromSessions(dataRoot, fullfile(pwd, 'Figure1_results'), ...
    'recomputeDecoder', true);
```

[`Figure1_fromSessions.m`](Figure1_fromSessions.m) exports panels B–F as `Figure1.pdf` and `Figure1.png` with a space for panel A. It also saves the results MAT file and CSV tables. The example refits the decoder from the session files.
