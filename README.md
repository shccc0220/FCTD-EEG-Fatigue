# FCTD for EEG-Based Driver Fatigue Detection

This repository contains the MATLAB implementation of **Feature-Coupled
Tensor Decomposition (FCTD)** for multimodal EEG brain-connectivity analysis
in driver fatigue detection.

The method constructs three complementary brain networks for each EEG trial:
covariance (COV), phase-locking value (PLV), and Liang-Kleeman information
flow (Causal). Tucker decomposition is then used to learn modality- and
state-specific bases, and each trial is projected across these bases to form
the full FCTD feature representation for SVM classification.

## Repository Layout

```text
FCTD/
  GetBN.m              # Precompute COV, PLV, and Causal brain networks
  main_Dataset1.m      # Dataset 1 main experiment with Full FCTD
  main_Dataset2.m      # Dataset 2 main experiment and ablation study
  FUNCTION/
    LiangMulti.m
    multi_causality_est.m
    pn_eegPLV.m
    tucker_core.m
```

Small auxiliary experiments from the manuscript, such as rank sensitivity,
t-SNE visualization, and latency analysis, are not included in this release.

## Requirements

- MATLAB with:
  - Signal Processing Toolbox: `designfilt`, `filtfilt`, `hilbert`
  - Statistics and Machine Learning Toolbox: `fitcsvm`, `signrank`
  - Parallel Computing Toolbox, optional but recommended for `parfor` in
    `GetBN.m`
- MATLAB Tensor Toolbox, installed separately:
  - Official site: <https://www.tensortoolbox.org/>
  - Required functions/classes: `tensor`, `tucker_als`

The Tensor Toolbox and MATLAB toolboxes are external dependencies and are not
redistributed in this repository.

## Data

The datasets are not redistributed with this code. Download them from the
original public sources and follow their licenses/citation requirements.

- Dataset 1: The original EEG data for driver fatigue detection  
  <https://figshare.com/articles/dataset/The_original_EEG_data_for_driver_fatigue_detection/5202739>
- Dataset 2: EEG driver drowsiness dataset  
  <https://figshare.com/articles/dataset/EEG_driver_drowsiness_dataset/14273687>

Expected local files:

```text
FCTD/
  Dataset1.mat
  Dataset2_fatigue.mat
```

`GetBN.m` expects:

- `Dataset1.mat` with variable `DataALL`, a `1 x 12` cell array.
- `Dataset2_fatigue.mat` with variable `EEG_Subject`, a `1 x 11` cell array.

After `GetBN.m` finishes, it writes:

```text
Features_Dataset1.mat
Features_Dataset2.mat
```

The main experiment scripts load these precomputed feature files.

## Setup

From MATLAB, add the repository functions and your Tensor Toolbox path:

```matlab
cd('path/to/FCTD');
addpath(genpath(fullfile(pwd, 'FUNCTION')));
addpath('path/to/tensor_toolbox');
```

If your Tensor Toolbox installation requires recursive paths, use:

```matlab
addpath(genpath('path/to/tensor_toolbox'));
```

## Usage

1. Precompute brain networks:

```matlab
GetBN
```

This step computes COV, PLV, and Causal networks for all subjects and saves
`Features_Dataset1.mat` and `Features_Dataset2.mat`. It can take a long time.

2. Run the Dataset 1 main experiment:

```matlab
main_Dataset1
```

This script evaluates only the full proposed FCTD setting on Dataset 1, using
subject-specific chronological 10-fold cross-validation.

3. Run the Dataset 2 main experiment and ablation study:

```matlab
main_Dataset2
```

This script evaluates the full FCTD setting and eight ablation variants:

- `V1_COV_Only`
- `V2_PLV_Only`
- `V3_CAU_Only`
- `V4_COV_PLV_Cross`
- `V5_COV_CAU_Cross`
- `V6_PLV_CAU_Cross`
- `V7_Simple_Concat`
- `V8_Self_Mapping_Only`
- `V9_Full_FCTD`

It also reports Wilcoxon signed-rank tests comparing V9 against the ablation
variants.

## Notes on Reproducibility

- Both main scripts use `rng(2026)`.
- Features are normalized within each training fold, and the same training
  statistics are applied to the corresponding test fold.
- The classifier is a linear SVM with `BoxConstraint = 1`.
- The chronological block-wise folds are used to reduce temporal leakage from
  adjacent EEG epochs.

## Citation

If you use this code, please cite the related manuscript after publication:

```text
High-Accuracy EEG-Based Driver Fatigue Detection Using Feature-Coupled Tensor
Decomposition for Multimodal Brain Connectivity Analysis.
```

Please also cite the original datasets and the Tensor Toolbox where applicable.
