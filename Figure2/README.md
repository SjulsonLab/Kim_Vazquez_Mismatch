# Figure 2

Open the repository root as the current folder in MATLAB. Use Statistics and Machine Learning Toolbox. Set `dataRoot` to the parent of the `05*` control experiment folder.

Figure 2 automatically loads the bundled CircStat functions for circular means and correlations. The files come from the CircStat version used for the saved Figure 2 analysis. See [CircStat](https://github.com/circstat/circstat-matlab) and its [BSD license](third_party/CircStat/LICENSE.txt). Set `circularStatsPath` to use a different copy.

## Make panel B

```matlab
addpath(fullfile(pwd, 'Figure2'))
dataRoot = '/path/to/MMN';
[axB, r] = figure2B(dataRoot);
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
