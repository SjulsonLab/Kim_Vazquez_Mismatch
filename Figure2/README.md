# Figure 2

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox. Set `dataRoot` to the parent of the `05*` control experiment folder.

Figure 2 loads its bundled CircStat functions automatically. [BSD license](third_party/CircStat/LICENSE.txt)

## Generate panels A, B, and D

```matlab
addpath(fullfile(pwd, 'Figure2'))
dataRoot = '/path/to/MMN';
[axB, r] = figure2B(dataRoot);  % Angular shifts
axA = figure2A(r);              % Population trajectories
axD = figure2D(r);              % Response magnitudes
```

To generate A or D on its own, pass `dataRoot` directly to `figure2A` or `figure2D`.

## Save a panel as PDF

```matlab
exportgraphics(ancestor(axB, 'figure'), 'Figure2B.pdf', 'ContentType', 'vector');
```

Use the axes and filename for your panel, such as `axA(1)` and `Figure2A.pdf`.
