# Resting-State EEG Connectivity Analysis Code

This repository contains MATLAB scripts accompanying the manuscript:

**Frequency-Specific Cognitive Control Network Hypoconnectivity in Adolescents With Elevated Externalizing Symptoms**

The repository contains analysis code only. Participant-level EEG connectivity files, questionnaire data, and participant identifiers are not included.

## Scripts

### `code/01_primary_maxstat_fwer.m`
Primary between-group connectivity analysis.

- independent-samples pooled-variance *t* statistic
- one common group-label permutation per iteration
- 5,000 permutations
- maximum absolute *t* statistic across all unique ROI-to-ROI connections and all seven frequency bands
- FWER correction performed separately for the CCN and DMN by running the script separately for each network
- Cohen's *d* for High-EXT minus Low-EXT
- 95% confidence interval for Cohen's *d* using inversion of the noncentral-*t* distribution

### `code/02_freedman_lane_internalizing.m`
Sensitivity analysis adjusting for internalizing symptoms.

- full model: connectivity ~ intercept + group + internalizing symptoms
- reduced model: connectivity ~ intercept + internalizing symptoms
- Freedman-Lane residual permutation
- one common participant permutation across all unique ROI-to-ROI connections and frequency bands
- max-|*t*| FWER correction within each network
- participant IDs are explicitly matched between EEG filenames and the covariate table before analysis

### `code/03_bpaq_correlations_fdr.m`
Brain-behavior analysis.

- Pearson correlations between five primary CCN connections and BPAQ total/four subscale scores
- 25 tests in total
- Benjamini-Hochberg FDR correction across all 25 correlations
- Fisher *r*-to-*z* 95% confidence intervals
- optional scatterplot for the Physical Aggression × left DLPFC-right IFJ association

## Software

The analyses were developed for MATLAB R2022a.

Functions used may require MATLAB toolboxes including Statistics and Machine Learning Toolbox. `mafdr` is used when the Bioinformatics Toolbox is available; otherwise the correlation script falls back to a local implementation of the standard Benjamini-Hochberg procedure.

## Input data format

### Connectivity files

Each participant is represented by one `.txt` file. The script assumes that frequency-specific ROI × ROI connectivity matrices are stacked vertically in the following band order:

1. Delta
2. Theta
3. Alpha
4. Beta1
5. Beta2
6. Beta3
7. Gamma

For a network with `R` ROIs, each input file should therefore contain at least `7 × R` rows and `R` columns.

The manuscript analyzes the two networks separately:

- CCN: 11 ROIs
- DMN: 7 ROIs

### Covariate table

The Freedman-Lane script expects a spreadsheet containing a participant ID column and the internalizing-symptom covariate. The default variable names in the public script are:

- `ID`
- `CBCL_INT`

These can be changed in the user-settings section.

### Correlation table

The correlation script expects columns corresponding to the five connectivity variables and five BPAQ variables used in the manuscript. Column names can be modified in the user-settings section.

## Reproducibility

Permutation analyses use a fixed random-number seed (`rng_seed = 0`) for reproducibility. The number of permutations is set to 5,000, matching the manuscript.

## Data availability

Participant-level data are not included in this repository. Data availability should be described in the associated manuscript in accordance with the applicable ethics approval, consent conditions, and privacy requirements.

## Privacy

Before publishing a fork or derivative of this repository, verify that no local file paths, participant identifiers, raw data, credentials, or other sensitive information have been committed.
