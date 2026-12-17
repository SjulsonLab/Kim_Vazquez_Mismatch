# Figure 4

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox. Set `dataRoot` to the parent of the `05*` control experiment folder.

## Generate panels B, C, and D

```matlab
addpath(fullfile(pwd, 'Figure4'))
dataRoot = '/path/to/MMN';
axB = figure4B(dataRoot, 'useParallel', false, 'printStats', false);
axC = figure4C(dataRoot);  % Off-manifold projections
axD = figure4D(dataRoot);  % Signed projections relative to the no-opto control
```

## Generate panel E

Use the CircStat copy bundled in the repository for the paired orientation shifts.

```matlab
circStatPath = fullfile(pwd, 'Figure2', 'third_party', 'CircStat');
axE = figure4E(dataRoot, 'circularStatsPath', circStatPath);
```

## Save a panel as PDF

```matlab
exportgraphics(ancestor(axB, 'figure'), 'Figure4B.pdf', 'ContentType', 'vector');
```

Use the axes and filename for your panel, such as `axE` and `Figure4E.pdf`.
