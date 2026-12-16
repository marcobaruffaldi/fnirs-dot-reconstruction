# fNIRS diffuse optical tomography reconstruction

University group project for **Imaging for Neuroscience**, University of Padua — **Homework 2, Group 2**.

MATLAB analysis of a color-naming fNIRS task, comparing diffuse optical tomography (DOT) reconstructions obtained with different source–detector array configurations.

## Project overview

The original course dataset contains measurements from **one adult participant**, acquired at **760 and 850 nm**. The acquisition has **114 source–detector channel pairs**, 3,488 samples and 32 stimulus events.

The analysis estimates changes in oxygenated and deoxygenated hemoglobin (**HbO** and **HbR**) and projects the reconstructed volumes onto the grey-matter surface of an MNI152 head model.

## Workflow

1. Visualize the 3D source–detector array and channel-distance distribution.
2. Identify noisy channels using mean-intensity and signal-to-noise criteria.
3. Convert intensity to optical-density changes and preprocess the signals using Homer2.
4. Compute baseline-corrected, block-averaged hemodynamic responses over **−2 to 15 seconds**.
5. Compare whole-array and good-channel sensitivity using the supplied Jacobians.
6. Reconstruct HbO/HbR with **Tikhonov regularization, parameter 0.1**, and project the results to the cortical surface.
7. Repeat the reconstruction retaining active channels with source–detector distance **≤40 mm**.
8. Compare the reconstructed maps at **0, 7 and 15 seconds**.

## Findings presented

The [coursework presentation](presentation/Hw2-Group2.pdf) reports a comparison between all-active-channel and distance-restricted reconstructions:

- The full array produced stronger and more spatially widespread reconstructed responses.
- The distance-restricted array produced more localized maps, interpreted in the slides as less affected by noise and extracerebral contributions.
- The displayed response peaked at approximately **7 seconds**, with frontal and parietal patterns discussed in relation to the color-naming task and array coverage.

These are the observations and conclusions documented in the supplied presentation. The original analysis code and earlier code variants are preserved in this repository.

## Contents

```text
run_project.m                  MATLAB entry point
Hw2_Group2.m                   Original group analysis script
removeNoisyChannels.m          Channel-quality helper
check_project_inputs.m         Checks for the required local inputs
assets/greyJet_rgb.csv         RGB visualization colormap
inputs/README.md               Required input files and directory layout
docs/                         Original assignment
presentation/                 Coursework presentation
archive/matlab/               Earlier analysis variants
```

## Run

Requirements: **MATLAB**, **Homer2**, **iso2mesh**, and the local course-provided inputs listed in [the input guide](inputs/README.md).

Place the inputs and toolbox folders in the repository root, then run:

```matlab
run_project
```

The entry point checks the local inputs, prepares the visualization colormap and launches the original script. The script displays the array, sensitivity and HbO/HbR reconstruction figures.

## Input availability

Participant-level `.nirs` data, the head-model MAT files and the **581 MB `GRINP.jac` Jacobian** are external inputs. They are not distributed in this repository. The Jacobian describes the supplied array/head-model sensitivity and contains two volumetric matrices of size **114 × 218,165**.

The source code and presentation are available for inspection. Reproducing the original reconstruction requires the corresponding authorized course inputs. `.gitignore` keeps these local inputs and external toolbox folders out of commits.

## Credits

**Group:** Marco Baruffaldi, Lorenzo Bazzica, Filippo Lo Giudice, Lorenzo Rostro and Camilla Sabbion.

**Course:** Imaging for Neuroscience, University of Padua, DOT/fNIRS component.

The repository includes the supplied assignment and the 11-slide group presentation. Homer2 and iso2mesh retain their original authorship and licenses and are installed separately.
