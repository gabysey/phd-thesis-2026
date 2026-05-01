# Subnuclear Protein Distribution Analysis — FIJI Macro Pipeline

A FIJI/ImageJ macro pipeline for quantitative analysis of subnuclear protein distribution relative to nuclear speckles. Developed for the analysis of HaloTag-DDX39B distribution and applied in the context of HSPA1 gene positioning at nuclear speckles, this pipeline is written to be condition-agnostic and adaptable to other nuclear proteins and experimental contexts.

## Overview

This pipeline takes multichannel fluorescence microscopy images and performs nuclear segmentation, nuclear speckle segmentation, and a series of quantitative measurements describing how a protein of interest ("Protein D") is distributed within the nucleus relative to speckle domains. Two versions of the macro are provided:

- **DAPI version** — Automated nuclear segmentation from a DAPI channel
- **Manual ROI version** — Manual nuclear ROI drawing for images without a DAPI channel

Both versions produce identical downstream measurements.

A third version, **Manual ROI v3** (`ProteinD_Distribution_Analysis_v3_ManualROI.ijm`), is also included. This version contains a fix that allows the macro to run to completion even when the High or Mid intensity tier is empty — a situation that arises in nuclei with low protein expression or in depletion experiments (e.g., siRNA knockdown, strong inhibitor treatments) where no pixels exceed the tier thresholds. In previous versions, the macro would crash when attempting to create overlap images for an empty tier. Version 3 defines the required image dimensions (`edtW2`/`edtH2`) before the conditional tier–speckle overlap blocks, and all tier metrics are reported as `NaN` when a tier is absent (with area fraction reported as `0`), so downstream analysis can proceed without manual intervention.

## Pipeline Steps

1. **Mean z-projection** of 7 central z-slices (axial span: 1.4 µm)
2. **Nuclear segmentation** — automatic (DAPI-based thresholding) or manual (user-drawn ROIs)
3. **Nuclear speckle segmentation** — rolling ball background subtraction followed by Otsu thresholding on the speckle marker channel, with Gaussian smoothing applied before thresholding
4. **Protein D measurements within the nuclear mask**, including:
   - Mean intensity, standard deviation, and coefficient of variation (CV)
   - Enrichment at speckles (mean intensity at speckles / mean intensity in the nucleoplasm)
   - Signal fractions at speckles vs. nucleoplasm
   - Three-tier classification of Protein D signal (High ≥ 2× nuclear mean; Mid 1.3–2× mean; Low < 1.3× mean), with area fractions, signal fractions, and tier ratios
   - Tier–speckle spatial overlaps
5. **Histogram analysis** — 100-bin normalized intensity distribution (fold-over-nuclear-mean) and cumulative distribution function (CDF)
6. **Radial intensity profile** from speckle edges

Visual verification checkpoints are built in at every segmentation step, and labeled overlay images are saved for quality control.

## Outputs

Each nucleus analyzed produces the following:

| Output | Description |
|---|---|
| **Summary CSV** | One row per nucleus with all quantitative metrics (mean, SD, CV, enrichment, signal fractions, three-tier area/signal fractions, tier ratios, tier–speckle overlaps) |
| **Histogram CSV** | 100-bin normalized intensity distribution and CDF values (columns: Bin_center_normalized, Fraction_of_nucleus, CDF) |
| **Radial Profile** | Intensity as a function of distance from speckle edges |
| **Overlay images** | Labeled segmentation overlays for visual verification |
| **Parameter log** | A log file recording all user-adjusted parameters for each run |

## Adjustable Parameters

### Interactive parameters (dialog at runtime)

The following parameters are set through a dialog box each time the macro is run:

| Parameter | Default | Description |
|---|---|---|
| Speckles / FITC channel | Channel 1 | Which channel contains the nuclear speckle marker |
| Protein D / Cy5 channel | Channel 2 | Which channel contains the protein of interest |
| DAPI channel | Channel 3 | Which channel contains DAPI (DAPI version only) |
| Central z-slice | Middle slice of the stack | The central slice for mean z-projection |
| Number of slices to project | 7 | Number of central z-slices to include in the mean projection (axial span: 1.4 µm at 0.2 µm z-step) |

### Script-level parameters (edit before running)

The following parameters are set in the `USER PARAMETERS` block at the top of the macro script. They can be edited before running to suit different experimental setups:

| Parameter | Variable name | Default | Description |
|---|---|---|---|
| Pixel size | `pixelSize` | 0.08 µm/pixel | Lateral pixel size of the microscope |
| Speckle Gaussian sigma | `speckleSigma` | 0.5 px (typical range 0.2–1.2) | Smoothing applied before Otsu thresholding |
| Speckle threshold method | `speckleThresh` | "Otsu" | Auto-threshold method for speckle segmentation |
| Rolling ball radius | `rollingBallRadius` | 10 px (typical range 7–40) | Background subtraction to separate speckle signal from nucleoplasmic background |
| Minimum speckle size | `minSpArea` | 5 px | Minimum object size for speckle segmentation (note: interpreted in µm² when image calibration is set) |
| High tier threshold | `foldHigh` | 2.0 | Fold-over-nuclear-mean above which pixels are classified as High (condensate) |
| Mid tier threshold | `foldMid` | 1.3 | Fold-over-nuclear-mean above which pixels are classified as Mid (network); pixels between `foldMid` and `foldHigh` |
| Max radial distance | `maxDist` | 60 px (~4.8 µm) | Maximum distance from speckle edge for the radial intensity profile |
| Radial bin width | `distBin` | 2 px (~0.16 µm) | Bin width for the radial intensity profile |
| Number of histogram bins | `nHistBins` | 100 | Number of bins for the normalized intensity histogram |

All parameters used for each run are recorded in the parameter log file.

## Requirements

- **FIJI/ImageJ**: ImageJ2 2.14.0 / ImageJ 1.54f (or compatible versions)
- Input images should be multichannel z-stacks with known pixel calibration

## How to Use

1. Open your z-stack in FIJI. The macro operates on the currently active image — it does not open a file dialog.
2. Run the appropriate macro version (`Plugins → Macros → Run...`).
3. The macro will pause at each segmentation step for visual verification. Adjust the Gaussian sigma, rolling ball radius, and minimum speckle size parameters as needed until segmentation is satisfactory.
4. Results are saved to an output directory that you select when prompted.

Downstream data compilation is performed in Microsoft Excel (with a ReadMe tab documenting all formulas), and visualization and statistical analysis are performed in GraphPad Prism 11.

## Application Context

This pipeline was developed for the analysis of DDX39B (HaloTag-DDX39B) distribution relative to nuclear speckles (EGFP-SON) in CHO C7MCP HaloTag-DDX39B clone 3D4 cells imaged on an Applied Precision OMX V4 microscope (z-step 0.2 µm, lateral pixel size 0.08 µm/pixel). Experimental conditions included No Treatment, triptolide (TPL), and KRIBB11 (an HSF1 inhibitor).

The macro code uses the generic label "Protein D" and is written to be condition-agnostic, making it adaptable to other proteins, speckle markers, cell lines, and experimental designs (e.g., inhibitor treatments, siRNA knockdown).

## Key Design Decisions

- **Tier-based classification over percentile-based**: The three-tier system (High/Mid/Low) uses fixed thresholds relative to the nuclear mean. This is deliberate — area fractions must be free to change between conditions to detect condensate formation, growth, or dissolution. Percentile-based approaches would obscure these changes by definition.
- **Graceful handling of empty tiers (v3)**: When a tier contains zero pixels (common in depletion experiments), the macro reports `NaN` for that tier's mean, signal fraction, ratios, and speckle overlaps, and reports `0` for its area fraction. This allows the macro to complete without errors and downstream analysis to handle missing tiers programmatically.
- **Per-image parameter tuning with logging**: Rather than fixing a single set of segmentation parameters across all images, parameters are adjusted per image with visual verification and logged for reproducibility.
- **Mean projection of central slices**: A mean projection of 7 central z-slices (1.4 µm axial span) is used rather than a maximum projection to better represent average protein concentration within the nuclear volume sampled.

## Citation

Citation to be added upon publication.
