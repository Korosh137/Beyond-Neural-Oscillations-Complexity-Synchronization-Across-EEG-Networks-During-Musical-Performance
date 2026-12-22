# Reproducing the main and supplementary EEG analyses

This guide accompanies the ninth revision of [Beyond Neural Oscillations: Complexity Synchronization Across EEG Networks During Musical Performance](./Music2_Main2.pdf) and its [supplementary material](./Music2_Supplementary.pdf). See the [repository overview](./README.md) for the author list and main findings.

Run [Music2.m](./Music2.m) once to generate the numerical results, Table 1, Tables S1–S3, Figures 1–8 and Figures S1–S7. The analysis compares each musician's EEG during six musical conditions with that musician's eyes-open Rest recording. Each musician contributes one estimate per available condition.

## Choose a starting point

| Available input | MATLAB command | Output |
| --- | --- | --- |
| Cleaned EEG recordings | `[M,Z] = Music2;` | All tables and figures, analysis exports and a verified results ZIP |
| Extracted results from a compatible full run | `[T,Tzip] = Music2('tables',R);` | All four tables and numerical checks without reading EEG |
| MATLAB and the required toolboxes only | `Music2('selftest')` | Synthetic checks of the analysis and export routines |

The tables-only option needs the original analysis exports, since the aggregate CSV files in the Overleaf project omit individual windows.

The [main launcher](./Music_EEG_Main_Analysis.m) preserves the earlier command name. With no arguments, `[M,Z] = Music_EEG_Main_Analysis;` runs the full ninth-revision analysis, including the observed-minus-surrogate test in Table S1. It forwards all options to the adjacent `Music2.m`. Use either command once.

## Requirements and data access

Use MATLAB R2022b or newer with the Java Virtual Machine enabled, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. Parallel Computing Toolbox is optional. The built-in reader handles the study's EEGLAB files without an EEGLAB installation.

The recordings are not distributed with the code. As described in the manuscript, researchers may request the cleaned EEG recordings from Jeremy Schlegel, subject to human-participant data-sharing restrictions and U.S. Army institutional release requirements. The analysis begins after EEG preprocessing and independent component rejection.

Place the original continuous 512 Hz recordings in one folder. Keep the original filenames, channel labels, and any companion `.fdt` files. Each `.set` file must contain the EEG samples or reference its companion file in the same folder.

The filename pattern is `D*_B*_T*_ICApruned.set`. For example, `D01_B01_T00_ICApruned.set` identifies dyad 1, musician 1, and Rest. File order affects the seeded examples and surrogate calculations.

| Code | Condition | Recordings after exclusions |
| --- | --- | ---: |
| T00 | Eyes-open Rest | 16 |
| T01 | Coordinated clapping | 16 |
| T02 | Call-and-response clapping | 14 |
| T03 | Familiar performance | 16 |
| T04 | Unfamiliar performance | 16 |
| T05 | Improvisation | 14 |
| T06 | Active listening | 16 |

The code excludes Dyad 9 because one musician also participated in Dyad 2. The expected cohort is 108 recordings from 16 musicians in Dyads 1–8, with one Rest recording per musician. Leave missing task recordings absent.

## Run the complete analysis

1. Set MATLAB's Current Folder to the directory containing `Music2.m`. Check which copy MATLAB will use and run the optional synthetic tests.

   ```matlab
   which Music2 -all
   Music2('selftest')
   ```

   A successful test prints `Music2 synthetic checks passed.` The test uses temporary files and does not require the study recordings.

2. Open `Music2.m` and find `BEGIN MUSIC2 SETTINGS` inside `Music2_settings`. Edit the paths there and save the file. Variables assigned in the Command Window do not override these local settings.

   ```matlab
   cfg.EEGFolder = 'D:\Music2\CleanedEEG';
   cfg.OutputRoot = 'D:\Music2\Results';
   cfg.ResumeFolder = '';
   ```

   Replace the example paths with your own. A blank `EEGFolder` enables automatic discovery followed by a folder picker if needed. Specify the folder explicitly if you have multiple dataset copies. If `OutputRoot` is blank, the program uses Downloads when available and the current folder otherwise.

3. Run the analysis in the MATLAB Command Window.

   ```matlab
   [M,Z] = Music2;
   paper = fullfile(M,'UNIFIED_PUBLICATION','REVISION_9');
   disp(paper)
   disp(Z)
   ```

   `M` is the timestamped run directory. `Z` is the verified ZIP saved beside it. Allow disk space for both. The overall progress bar shows the current stage, total completion, elapsed time, remaining time, and estimated finish time.

The default settings use `parfor` for independent recordings when a parallel pool is available. Set `cfg.UseParallel = false` for serial execution. Set `cfg.MaxWorkers` to a positive integer to limit a new pool, or leave it at `0` for the default pool size.

For a partial run, use `Music2('main')` for Figures 1–8 or `Music2('supplement')` for Figures S1–S7. Both modes compute the primary window diagnostics, surrogate networks and tables because the supplementary comparisons require the same paired observations. The [supplementary launcher](./Music_EEG_Supplementary_Analysis.m) runs `Music2('supplement')` with the settings in the adjacent `Music2.m`. Skip it if you have already run the full analysis.

## Locate the manuscript outputs

The paths below are relative to `paper`. Each table has a numerical CSV and a LaTeX fragment. For Overleaf, replace the corresponding `tabular*` block with the fragment, keeping the existing caption, label, and table environment.

| Table | Files | Contents |
| --- | --- | --- |
| 1 | `Table1.csv`, `Table1.tex` | Primary changes in CS, 95% BCa intervals, power-adjusted estimates, and Holm-adjusted probabilities |
| S1 | `TableS1.csv`, `TableS1.tex` | Six shared edges, first 39 windows, eight IAAFT networks, and the observed-minus-surrogate contrast with Holm-adjusted probabilities |
| S2 | `TableS2.csv`, `TableS2.tex` | Unadjusted and crossing-rate-adjusted changes with corrected musician-level probabilities |
| S3 | `TableS3.csv`, `TableS3.tex` | Matched signed CS levels at Rest and during each task for full, early, and late recordings |

After a full run, all 15 figure PDFs are in `figures/`. The filenames match the ninth-revision Overleaf project.

| Figure | PDF | Content |
| --- | --- | --- |
| 1 | `Fig01.pdf` | Electrode assignments for the five scalp regions |
| 2 | `Fig02.pdf` | Observed CP1 window, stripe transitions, and entropy fit |
| 3 | `Fig03.pdf` | Temporal and Central scaling trajectories |
| 4 | `Fig04.pdf` | Six task-minus-Rest CS networks |
| 5 | `Fig05.pdf` | Changes for ten regional pairs across six conditions |
| 6 | `Fig06.pdf` | Comparison with EEG correlation and phase-locking value |
| 7 | `Fig07.pdf` | Musician-level estimates and bootstrap intervals |
| 8 | `Fig08.pdf` | Window-matched EEG features and power-adjusted CS |
| S1 | `S01_MDEA_SCALING.pdf` | Representative entropy fits in 10,000-sample windows |
| S2 | `S02_STRIPE_VALIDATION.pdf` | Stripe-width sensitivity and fit quality |
| S3 | `S03_SURVIVAL_FITS.pdf` | Waiting-time survival fits |
| S4 | `S04_MATCHED_STRIPE_CS.pdf` | Five-region CS across three stripe widths |
| S5 | `S05_RENEWAL_DEPENDENCE_AGING.pdf` | Interval order and residual life |
| S6 | `S06_RENEWAL_CONTROLS.pdf` | Simulated independent and dependent interval sequences |
| S7 | `S07_GLOBAL_MULTIPLICITY.pdf` | False discovery rate corrections across 540 contrasts |

The combined figure PDFs are in `FIGURES/MAIN/MAIN_FIGURES.pdf` and `UNIFIED_PUBLICATION/SUPPLEMENTARY/ALL_SUPPLEMENTARY_FIGURES.pdf`, relative to `M`. Fonts and margins may vary across systems, particularly for Figure 4, which was redrawn for the manuscript.

## Verify the results

After the full run, check the output files and display any differences from the 59 reference values stored in the code.

```matlab
assert(isfile(Z) && isfile(fullfile(M,'RUN_COMPLETE_ALL.txt')))
assert(numel(dir(fullfile(paper,'figures','*.pdf'))) == 15)
for name = ["Table1","TableS1","TableS2","TableS3"]
    assert(isfile(fullfile(paper,name + ".csv")))
    assert(isfile(fullfile(paper,name + ".tex")))
end
checks = readtable(fullfile(paper,'Revision9_checks.csv'));
passed = ismember(lower(string(checks.Matches)),["1","true"]);
disp(checks(~passed,:))
assert(height(checks) == 59 && all(passed))
```

An empty table of differences indicates agreement at the reported precision. The code compares estimates with the reference values after writing the results. If a check fails, compare the `Computed` and `Reported` columns, then check the cohort counts, file order, and analysis settings. ZIP verification checks the archive's integrity separately.

| Quantity | Ninth revision |
| --- | ---: |
| Mean task-minus-Rest CS across six condition estimates | +0.1761 |
| Mean after adjustment for alpha and beta power | +0.1842 |
| Mean after separate adjustment for regional stripe-crossing rates | +0.1929 |
| Mean early and late changes | +0.2044 and +0.1381 |
| Mean change across eight IAAFT surrogate networks | −0.0555 |
| Mean observed change minus mean surrogate change | +0.2317 |
| Holm-adjusted p-values for the six observed-minus-surrogate comparisons | 0.00073–0.00189 |
| Positive edge–condition changes across all nine window settings | 531 of 540 |

`Results.csv` contains the numerical summaries. `MatchedLevels.csv` gives the condition-specific Rest and task means, early and late estimates, and changes in correlations between regional DFA1 trajectories. The `analysis_tables/` directory contains the underlying aggregate results. For example, `OBSERVED_EXAMPLES.csv` identifies the measured values in Figures 2 and 3, and `FIG04_SCALE.csv` records the network color scale.

The supplementary analyses can be traced to `S1_STRIPE_DIAGNOSTICS.csv` for stripe width and survival fits, `S2_INTERVAL_ORDER.csv` and `S2_RESIDUAL_LIFE.csv` for Figure S5, `S2_CONTROLS.csv` for Figure S6, and `GLOBAL_540_CONTRAST_FDR.csv` for Figure S7. The S1 and S2 prefixes on these CSVs identify supplementary **sections**.

### How to interpret the estimates

Modified diffusion entropy analysis (MDEA) estimates a scaling exponent in each channel and window. The primary analysis uses 6.4-second windows (3,277 samples at 512 Hz), 50% overlap, stripe width 0.18, Rule 1 and fitting fractions 0.20–0.80. The nine settings combine 3.2, 6.4 and 9.6 seconds with 0%, 50% and 75% overlap. The separate 10,000-sample diagnostics in Figures S1–S3 use a different channel selection and averaging procedure.

The five regions are Temporal, Frontal, Central, Parietal and Occipital. The files `ROI_DEFINITIONS.csv` and `EDGE_ORDER.csv` in the run directory give the electrode assignments, minimum channel counts and ordering of the ten regional pairs. Available pairs can vary across musicians.

CS is the signed Spearman correlation between two regional scaling trajectories. For Table 1, the code subtracts Rest from task CS on each paired edge, averages the available changes within each musician, then averages musicians equally. Figures 4 and 5 give equal weight to each displayed edge–condition mean. This explains the difference between the mean of the 60 cells (+0.1714) and the mean of the six musician-level estimates (+0.1761).

The primary analysis uses 5,000 musician bootstrap resamples per condition. In each of 10,000 randomizations, a musician receives the same random sign across their available conditions. The power, shared-edge, duration, crossing-rate, and observed-minus-surrogate checks enumerate all musician sign patterns. Each family of six comparisons receives a separate Holm correction.

Table S2 adjusts for both regional crossing rates in a separate model from band power. Table S3 uses the first and last `floor((N-1)/2)` windows of each recording of `N` windows. Omitting the central one or two windows prevents the two portions from sharing EEG samples. Rest always came first, so this descriptive comparison cannot separate the effects of task and recording order.

### Reproduce the observed-minus-surrogate comparison in Table S1

For each musician and task, the code subtracts the mean of the eight iterative amplitude-adjusted Fourier transform (IAAFT) task-minus-Rest changes from the observed change. All nine networks use the same paired edges. Each musician contributes one difference, denoted by G in Supplementary Section S3.3. The two-sided test compares the absolute mean difference with its distribution over all musician sign flips. Holm correction covers the six conditions in this comparison. The test assumes independent musicians and sign symmetry under the null. Its interpretation is conditional on the surrogate procedure.

After a full run, inspect the estimated differences and corrected probabilities.

```matlab
s1 = readtable(fullfile(paper,'TableS1.csv'));
disp(s1(:,{'Condition','N','ObservedMinusIAAFT','IAAFTHolmP'}))
```

The file `analysis_tables/Exploratory_IAAFT_networks.csv` contains each replicate mean, the number of positive musician differences and the raw and adjusted probabilities. Independent randomization also changes alignment across channels and continuity across overlapping windows. These tests cannot isolate nonlinear coupling or establish the physiological source of the observed changes.

Keep the default random seeds, eight IAAFT replicates per channel-window, and 20-iteration limit. Setting `cfg.IAAFTReplicates` to zero disables the surrogate analysis and omits Table S1.

## Rebuild the tables from a previous run

Extract the full analysis ZIP first. Select the directory containing both `FULL_COHORT_ROBUSTNESS` and `UNIFIED_PUBLICATION`. The code reads primary statistics from `UNIFIED_PUBLICATION/STATISTICAL_VALIDATION/` and matched changes from `FULL_COHORT_ROBUSTNESS/`. It also requires `FULL_COHORT_ROBUSTNESS/MDEA_WINDOW_DIAGNOSTICS/CHANNEL_WINDOWS.csv` with all eight IAAFT replicate columns.

```matlab
R = uigetdir(pwd,'Select the extracted Music2 run folder');
assert(~isequal(R,0),'No run folder selected.')
[T,Tzip] = Music2('tables',R);
disp(T)
disp(Tzip)
```

A complete eighth-revision run with the required exports also works. The ninth-revision code recomputes the observed-minus-surrogate test from its channel-window and edge exports. It writes the four tables, checks and `Exploratory_IAAFT_networks.csv` directly into a new folder `T` beside the original run and saves a separate ZIP. The original run remains unchanged. This mode skips figure generation.

## Resume or recover a run

For an interrupted analysis, set `cfg.ResumeFolder` in the settings block to the timestamped run directory containing `RUN_MANIFEST.mat`, then repeat the original command. The code reuses completed recording checkpoints. Keep the same EEG directory, filenames, file sizes, modification times, analysis source, IAAFT settings, and example seed. Clear `cfg.ResumeFolder` before starting a fresh run.

If only ZIP creation failed, select the completed run folder containing `RUN_MANIFEST.mat` and the appropriate `RUN_COMPLETE_*.txt` marker.

```matlab
R = uigetdir(pwd,'Select the completed Music2 run folder');
assert(~isequal(R,0),'No run folder selected.')
[~,Z] = Music2('zip',R);
```

Keep the EEG files, full run directory, and results ZIP outside the public repository. Logs, checkpoints, and intermediate tables can contain participant codes, local paths, and derived EEG data. Remove local path settings before committing changes to `Music2.m`.

## Optional standalone functions

`Music2.m` calls its own local functions. The three separate files are available for inspecting individual recordings or trajectories. Editing a standalone copy has no effect on the full analysis.

| Function | Use |
| --- | --- |
| [read_set_file.m](./read_set_file.m) | Read one cleaned recording and its sampling rate, times and channel labels. |
| [MDEAcorrected.m](./MDEAcorrected.m) | Estimate one channel's scaling exponent and inspect the detected stripe transitions and fitted lag range. |
| [CS_reliability_test_scaling_series_Strength.m](./CS_reliability_test_scaling_series_Strength.m) | Explore the Pearson correlation of two supplied trajectories with shift, phase and bootstrap diagnostics. The paper uses signed Spearman networks and reconstructs IAAFT networks from EEG windows. |

To inspect the first window of a recording, select a cleaned file and run the following commands. The result describes a single channel. Estimating CS requires two regional trajectories across windows.

```matlab
[file,folder] = uigetfile('*.set','Select one cleaned EEG recording');
assert(~isequal(file,0),'No recording selected.')
[data,fs] = read_set_file(fullfile(folder,file));
assert(fs == 512,'Expected the 512 Hz study recordings.')
window = data(1,1:round(6.4*fs),1);
[delta,info] = MDEAcorrected(window,0.18,1,0.20,0.80,0);
disp([delta info.NumEvents])
```
