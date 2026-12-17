# Figure 3

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox and the processed session files. Set `dataRoot` to the parent of the `05*` control experiment folder.

## Make panels B and C

```matlab
addpath(fullfile(pwd, 'Figure3'))
dataRoot = '/path/to/MMN';
[axB, r] = figure3B(dataRoot);  % Standard versus deviant decoding
axC = figure3C(r);              % Signed off-manifold projections
```

To generate C on its own, pass `dataRoot` directly to `figure3C`.

## Save a panel as PDF

```matlab
exportgraphics(ancestor(axB, 'figure'), 'Figure3B.pdf', 'ContentType', 'vector');
```

Use `axC` and `Figure3C.pdf` to save panel C.
