# Figure 3

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox and the processed session files. Set `dataRoot` to the parent of the `05*` control experiment folder.

## Make panels B and C

```matlab
addpath(fullfile(pwd, 'Figure3'))
dataRoot = '/path/to/MMN';
[axB, r] = figure3B(dataRoot);
axC = figure3C(r);
exportgraphics(ancestor(axB, 'figure'), 'Figure3B.pdf', 'ContentType', 'vector');
```

- [`figure3B.m`](figure3B.m) plots held-out standard-versus-deviant decoding within each orientation.
- [`figure3C.m`](figure3C.m) plots held-out signed projections on off-manifold novelty axes.

The panels use the same cross-validation run. Pass `dataRoot` to `figure3C` to compute the analysis and draw panel C on its own. The default run uses five repeats of five folds and one million sign flips per test.

## Save the combined figure

```matlab
r = Figure3_fromSessions(dataRoot, fullfile(pwd, 'Figure3_results'));
```

[`Figure3_fromSessions.m`](Figure3_fromSessions.m) saves the combined B/C figure as `Figure3.pdf` and `Figure3.png`. It also saves a results MAT file in the output folder. Load its `results` variable and pass it to either panel function to draw the panel again.
