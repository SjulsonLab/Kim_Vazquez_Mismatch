# Figure 2

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox and CircStat. Set `dataRoot` to the parent of the `05*` control experiment folder, and set `circStatPath` to the folder containing `circ_mean.m` and `circ_corrcc.m`.

If CircStat is already on the MATLAB path, omit the `circularStatsPath` name and value from the calls.

## Make panel B

```matlab
addpath(fullfile(pwd, 'Figure2'))
dataRoot = '/path/to/MMN';
circStatPath = '/path/to/CircStat';
[axB, r] = figure2B(dataRoot, [], 'circularStatsPath', circStatPath);
exportgraphics(ancestor(axB, 'figure'), 'Figure2B.pdf', 'ContentType', 'vector');
```

[`figure2B.m`](figure2B.m) plots session-level angular shifts. `r.sessionSummary.B` contains the plotted values and `r.stats.B` contains the tests. The shared analysis runs 100 decoding repeats per eligible session by default.

## Draw the other panels from the same run

```matlab
figure2A(r);
figure2D(r);
```

- [`figure2A.m`](figure2A.m) shows three views of the example session's population trajectories.
- [`figure2D.m`](figure2D.m) plots standard and deviant response gains in the full space and on the stimulus manifold.

Each panel can also start from the data folder. Use the same arguments as in the `figure2B` example to compute the shared analysis.

## Save the combined figure

```matlab
r = Figure2_fromSessions(dataRoot, fullfile(pwd, 'Figure2_results'), ...
    'circularStatsPath', circStatPath);
```

[`Figure2_fromSessions.m`](Figure2_fromSessions.m) saves `Figure2.pdf` and `Figure2.png` with panels A, B, and D and a space for panel C. It also saves a results MAT file and CSV tables. Use `'exampleSession', sessionName` to select panel A's session by folder name.
