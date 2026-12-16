# Required local inputs

Place the following files and folders in the **repository root**, alongside `Hw2_Group2.m`:

```text
S117_Color.nirs
GRINP.jac
vol2gm.mat
MNI152_headModel/
    HeadVolumeMesh.mat
    GMSurfaceMesh.mat
    ScalpSurfaceMesh.mat
    TissueMask.mat
    ...remaining supplied model files
homer2/
iso2mesh-master/
```

These course-provided inputs and third-party toolbox folders are external to this repository.

## Data schema

- **`S117_Color.nirs`** is a MATLAB-format file containing `SD`, `d`, `s`, `t` and `aux`. `d` has shape **3488 × 228**; measurements cover 114 channel pairs at two wavelengths, 760 and 850 nm.
- **`GRINP.jac`** is a MATLAB 7.3/HDF5 file containing the Jacobian cell array `J`. Each of its two entries has a `.vol` matrix of shape **114 × 218165**. The supplied file occupies **581494758 bytes**.
- **`vol2gm.mat`** contains a sparse **30327 × 218165** projection matrix.
- **`MNI152_headModel/`** contains the supplied volume and surface meshes, tissue mask and anatomical reference points.

## Visualization colormap

The small `assets/greyJet_rgb.csv` file contains only a **64 × 3 RGB colormap**, with no participant measurements. `run_project.m` converts it to the `greyJet.mat` file expected by the original script.

## Execution

Use the matching course dataset, registered array and head model together. Once the inputs are in place, run `run_project` in MATLAB. Without them, the input checker lists the missing paths before the analysis starts.
