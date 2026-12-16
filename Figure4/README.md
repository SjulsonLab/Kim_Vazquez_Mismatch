# Figure 4

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox and the processed session files. Set `dataRoot` to the parent of the `05*` control experiment folder. Panel E also uses CircStat.

## Make panel B and see its p-values

```matlab
addpath(fullfile(pwd, 'Figure4'))
dataRoot = '/path/to/MMN';
[axB, rB] = figure4B(dataRoot, 'useParallel', false);
disp(rB.statisticsReport.table(:, {'Comparison', 'NPairs', 'PValue'}))
exportgraphics(ancestor(axB, 'figure'), 'Figure4B.pdf', 'ContentType', 'vector');
```

[`figure4B.m`](figure4B.m) plots orientation decoding in the full population, stimulus subspace, off-manifold subspace, and top-down subspace. It prints raw p-values and the number of paired sessions by default. The example fits the decoder serially.

## Make panels C–E

```matlab
circStatPath = '/path/to/CircStat';
axC = figure4C(dataRoot);
axD = figure4D(dataRoot);
axE = figure4E(dataRoot, 'circularStatsPath', circStatPath);
```

- [`figure4C.m`](figure4C.m) plots no-opto and opto projections on the off-manifold novelty axis.
- [`figure4D.m`](figure4D.m) plots signed on- and off-manifold projections relative to the no-opto control.
- [`figure4E.m`](figure4E.m) plots paired orientation shifts with and without ACC inhibition. Set `circStatPath` to the folder containing `circ_mean.m` and `circ_corrcc.m`.

If CircStat is already on the MATLAB path, omit the `circularStatsPath` name and value from the calls.

## Save the combined figure

```matlab
r = Figure4_fromSessions(dataRoot, fullfile(pwd, 'Figure4_results'), ...
    'circularStatsPath', circStatPath, 'BOptions', {'useParallel', false});
```

[`Figure4_fromSessions.m`](Figure4_fromSessions.m) shares the geometry fit for panels C and D by default. It exports panels B–E as `Figure4.pdf`, `Figure4.png`, and `Figure4.fig`, with spaces for panels A and F. It also saves the statistics report.
