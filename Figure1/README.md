# Figure 1

Open the repository root as the current folder in MATLAB and run these commands in the Command Window.

## Draw the schematic in panel B

```matlab
addpath(fullfile(pwd, 'Figure1'))
axB = figure1B();
```

[`figure1B.m`](figure1B.m) draws the schematic with MATLAB alone.

## Generate panels C–F from session files

Use Statistics and Machine Learning Toolbox. Set `dataRoot` to the parent of the `05*` control experiment folder.

```matlab
dataRoot = '/path/to/MMN';
[axC, rates] = figure1C(dataRoot);  % Response-index distributions
axD = figure1D(rates);              % Session-average firing rates
axE = figure1E(rates);              % Response-polarity plots
axF = figure1F(dataRoot);           % Standard versus deviant decoding
```

Panels D and E can also take `dataRoot` directly to compute their own rates.

## Save a panel as PDF

```matlab
exportgraphics(ancestor(axB, 'figure'), 'Figure1B.pdf', 'ContentType', 'vector');
```

Use the axes and filename for your panel, such as `axE(1)` and `Figure1E.pdf`.
