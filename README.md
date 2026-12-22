# Beyond Neural Oscillations: Complexity Synchronization Across EEG Networks During Musical Performance

Korosh Mahmoodi, Sabrina Sullivan, Jeremy Schlegel, Scott Kerick, David L. Boothe, and J. Cortney Bradford

[Main paper](./Music2_Main2.pdf) · [Supplementary material](./Music2_Supplementary.pdf) · [MATLAB reproduction guide](./README_Music_EEG.md)

We studied how the temporal scaling of scalp EEG fluctuates across five regions within each musician. The analysis uses 108 recordings from 16 professional musicians in eight dyads. For each pair of regions, complexity synchronization (CS) is the signed Spearman correlation between their scaling trajectories, estimated with modified diffusion entropy analysis (MDEA).

Across six musical conditions, the mean change from eyes-open Rest was **+0.176**. The corresponding change was +0.184 after adjustment for regional alpha and beta power and −0.056 in networks reconstructed from iterative amplitude-adjusted Fourier transform (IAAFT) surrogates. Rest always came first, so the comparison cannot separate musical engagement from recording order or other changes in behavioral state.

## Run the analysis

Use [Music2.m](./Music2.m) for the ninth revision. One run produces the numerical results, Table 1, Tables S1–S3, Figures 1–8 and Figures S1–S7. The file includes its own EEG reader and analysis functions.

Use MATLAB R2022b or later with the JVM enabled, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. Parallel Computing Toolbox is optional. Set the MATLAB Current Folder to this repository and check the installation without EEG data.

```matlab
which Music2 -all
Music2('selftest')
```

For the full analysis, set `cfg.EEGFolder` and `cfg.OutputRoot` in the settings block of `Music2.m` or use automatic folder selection. Run the following commands in MATLAB.

```matlab
[M,Z] = Music2;
paper = fullfile(M,'UNIFIED_PUBLICATION','REVISION_9');
```

The folder `paper` contains the figures, tables and `Revision9_checks.csv`. The variable `Z` gives the path to the full results ZIP. The [reproduction guide](./README_Music_EEG.md) maps each figure and table to its output file and explains how to check 59 reported values, resume an interrupted run or rebuild tables from existing results.

The older `Music_EEG_Main_Analysis.m` lacks the observed-minus-surrogate tests in Table S1. Use `Music2` for all results reported here. The [supplementary launcher](./Music_EEG_Supplementary_Analysis.m) calls the same file in supplementary mode.

## Data access and license

The cleaned EEG recordings are available on reasonable request from Jeremy Schlegel, subject to human-participant data-sharing restrictions and U.S. Army institutional release requirements. Keep the recordings, checkpoints and full results archives outside the public repository.

The [MIT License](./LICENSE) covers the software. It does not grant access to the EEG recordings.
