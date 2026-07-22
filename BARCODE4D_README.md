# BARCODE 4D

BARCODE 4D extends BARCODE to data with a depth axis. The original program assumed the
third axis of a file was time and measured every frame as a flat image. If a z-stack was handed to the original program, it was automatically analyzed as a movie. BARCODE 4D makes the choice explicit, adds a true volumetric pipeline (3D connectivity, volumes, surface meshing, curvature, 3D flow, packing topology), and puts anisotropic data onto a cubic grid before measuring it.

This document covers what is new. For the branches, metrics and post-processing that
BARCODE 4D inherits unchanged, see [README.md](README.md) and the
[BARCODE 2.0 tutorial](https://www.livingbam.org/barcode-2-tutorial).

---

## Choosing what your data is: the three analysis modes

The same file can be analyzed in three different ways. The mode names two
independent properties: whether the analyzed unit is a **plane or a volume**, and which
axis the data is **analyzed along** (which is what a "change" metric describes, and whether
flow is a velocity at all).

| Dimensions | What your data is                                                                             | Analysed unit | Change metrics run along        | Optical flow                    |
| ---------- | --------------------------------------------------------------------------------------------- | ------------- | ------------------------------- | ------------------------------- |
| `xyt`      | **2D + T** — a planar movie (a 3-dimensional array), original BARCODE                         | one plane     | time                            | yes, a true velocity (μm/s)     |
| `xyz`      | **3D, measured as 2D over Z** — a z-stack read slice by slice                                 | one plane     | depth                           | no, and the columns are omitted |
| `xyz`      | **3D, measured as a single volume** — full 3D volume                                          | one volume    | no, and the columns are omitted | no, and the columns are omitted |
| `xyzt`     | **Volumetric** — full 4D, volumes over time (a single volume is this mode with one timepoint) | one volume    | time                            | yes, 3D Lucas–Kanade            |

Notes that matter in practice:

- **`xyt` is the original BARCODE behaviour** and the reference-validated path. Leaving
  the mode alone reproduces BARCODE 2.0 exactly, byte for byte in the CSV headers.
- **`xyz` runs no flow at all.** Displacement between focal planes is not motion, so a
  velocity would be meaningless; `core/modes.py` marks the mode as not supporting flow
  and the flow columns never appear. If the Optical Flow branch is ticked in `xyz`, the
  run prints a note and skips the branch rather than aborting. The `xyz` Change metrics
  are renamed in the CSV — `Maximum Island Area Change (over Z)`, `Kurtosis Change (over
  Z)` and so on — because a depth trend read as a time trend is a silent scientific
  error.
- **Volumes, meshing, curvature, 3D flow, packing topology and per-object statistics are
  `xyzt` only.** They need a volume to exist as the analysed unit.

### Setting the mode in the GUI

1. **Execution Settings → Analysis Mode → "Volumetric (3D) Analysis"** (a checkbox).
   Tick it when the third axis is **depth**; leave it unticked when it is **time**.
   Unticked is `xyt`.
2. **Volumetric (3D) Settings → "Measure each z-stack as:"** (two radio buttons), which
   only applies when the checkbox above is ticked:
   - **One 3D object** → `xyzt`. Volumes, sphericity and 3D connectivity measured on the
     whole stack at once. Meshing, curvature and 3D flow are possible only here, each
     switched on separately.
   - **Separate 2D slices through depth** → `xyz`. Each slice measured as a flat image;
     Change metrics describe variation with depth.

---

## Isotropic resampling

**If your data is anisotropic, leave "Resample to Isotropic Voxels" on.**

A typical confocal stack has voxels taller than they are wide. Throughout this section,
**R** is the **anisotropy ratio** of your data — the coarsest voxel edge divided by the
finest, which for an ordinary stack is just

> **R = z step ÷ xy pixel size**

Most 3D metrics are defined on a cubic grid, and on acquired voxels they measure the grid
as much as the sample:

- **Shape and anisotropy.** A perfect sphere imaged on a grid of ratio R, measured in
  voxel index space, reports an anisotropy of ≈ R — which is just the grid's own ratio,
  not a property of the object. (`tests/test_isotropy_validity.py` pins this: a sphere on
  an R ≈ 4.6 grid came back at ~4.56.)
- **3D connectivity.** 26-connectivity treats a step in z as equivalent to a step in x.
  On anisotropic voxels one z step is R× the physical distance of one x step, so what
  counts as "touching" depends on orientation.
- **Surface meshing.** The mesh's triangle-size bound (`maxrad`) is a single radius for
  all three axes. There is no correct value for it on non-cubic voxels.
- **Packing topology.** Contact is counted in voxel faces and gaps are bridged by a voxel
  dilation, so one voxel of dilation spans R times as much physical distance in z as it
  does in xy — whether a contact clears the threshold then depends on its orientation
  rather than its area.

**Note: a segmentation is not required.** The isotropic grid is fully determined by the
acquired spacing; a mask was only ever a convenient target. With a mask, image and mask
are put on one grid together. Without one, the image is resampled from its own spacing
and the run prints what it did, naming the ratio it found and the slice count before and
after:

```
no segmentation; resampled to <xy step> um isotropic from the acquired spacing
(z <z step> / xy <xy step> um, <R>x anisotropic): <N> -> <N_iso> slices.
```

**The analysed field stays the whole acquired field of view.** Resampling does not crop.
Every "fraction of volume" metric is a fraction of the analysed box, so cropping per file
would give each file its own denominator and an object shrinking would be
indistinguishable from the box tightening around it. (`Crop to the Mask's Bounding Box`
exists, is off, and should stay off — it is kept only for reproducing older cropped runs.
Use the Z Range to analyse less than the full field.)

### Getting the voxel size right

Resampling can only be as good as the spacing it is told. On the Volumetric tab:

| Setting                       | Left at 0 it reads         | Set it when                                                                                              |
| ----------------------------- | -------------------------- | -------------------------------------------------------------------------------------------------------- |
| **Z Step [microns]**          | ImageJ `spacing` metadata  | the file has no spacing tag, or the tag is wrong                                                         |
| **XY Pixel Size [microns]**   | the TIFF `XResolution` tag | same                                                                                                     |
| **Mask Voxel Size [microns]** | the image's xy pixel size  | your mask sits on the acquired grid rather than a finer isotropic one — then pass the image's **z step** |

ND2 files carry both spacings in their metadata and are read automatically.

One related trap that is *not* about geometry but bites the same way: **Frame Interval
[seconds]** (under 3D Optical Flow) falls back to the file's ImageJ `finterval` tag when
left at 0, and on stacks exported one timepoint per file that tag often describes the z
acquisition or is simply left at 1. Speed is a distance divided by this number, so an
unset interval silently turns μm/frame into something labelled μm/s. Set it explicitly.

### The slice-index ambiguity

Once resampling is in play, "slice 46" is ambiguous: an N-slice acquired stack becomes
roughly R × N slices on the isotropic grid, so the same index means two very different
depths (at R ≈ 4.6, a 54-slice stack becomes ~250). **Z Range Units** therefore offers
three readings:

- `acquired` — indices into the stack as acquired (the default)
- `isotropic` — indices on the isotropic grid
- `microns` — physical depth from the bottom of the stack, which cannot be misread either
  way and is the safest choice when sharing a configuration

`Z Range End = 0` always means "to the end"; for the two index units, negatives count
back from the end as in Python slicing. The `Z Range Start` / `Z Range End` columns
(enabled by **Record Analysed Range**) always report indices into the **acquired** data,
before any resampling.

### Cost, and when to turn it off

Upsampling z by R multiplies the array by the same factor, so memory and runtime scale
with your acquisition's anisotropy — a stack at R ≈ 5 becomes roughly five times the
data. Turning **Resample to Isotropic Voxels** off is legitimate for:

- **already-isotropic data** (the pipeline detects this and skips the work anyway, so the
  setting costs nothing there);
- **`xyz` mode**, where every metric is an in-plane 2D quantity and the z step never
  enters the mathematics at all;
- **reproducing an older run** that predates the resampling.

It is not a reasonable way to save time on an anisotropic `xyzt` run. If you turn it off
there, the run records `isotropic: not_requested` in its provenance, packing topology
comes back empty, and the shape metrics describe a grid-distorted object.

---

## Volumetric Settings

Everything here is inert unless "Volumetric (3D) Analysis" is ticked on Execution
Settings. Every control carries a hover popup with the full explanation; this is the map.

**Voxel Size** — Z Step, XY Pixel Size

**File Layout** — Axis Order (ex. TZXY)

**Z Range / Time Range** — Start, End and Units for each. The user is able to select for a range in time and along the Z axis to create a subset of the original stack to run the analysis on.

**Segmentation** — *Use Segmentation Masks*, a root folder, a filename regex and a path
template. A resolved mask **replaces intensity thresholding as the binarization**;
intensity statistics and autocorrelation still use raw voxels. 

**Optional Metrics** — each off by default so the barcode does not widen unless the
quantity is actually of interest: Per-Object Size Statistics; Packing Topology (with
minimum contact, gap bridging and border-object exclusion); Broadest Slice & Clipping
Flag; Minimum & Maximum Curvature; In-Mask Intensity Statistics; Total & Mean Intensity;
Record Analysed Range.

**3D Optical Flow** — spatial / temporal / neighbourhood sigmas, reliability percentile,
frame interval, downsampling, and *Flow Metrics Inside Mask Only*. Two things to know:
each analysed timepoint needs a **contiguous** window of `6 × t_sigma + 1` volumes
centred on it (7 at the default), so shorter series are skipped rather than approximated;
and Flow Downsampling must be held **fixed across a dataset**, because block-averaging
changes the gradient-derived metrics substantially (Curl roughly halved and Velocity
Correlation Length nearly doubled going from 1 to 2 on a test nucleus) even though Speed
barely moves.

**Surface Meshing** — *Mesh the Segmented Surface* and its parameters (max radius and its
units, area fraction, isovalue, smoothing iterations / alpha / beta, curvature, curvature
cap and outlier handling, OBJ export). Meshing needs an isotropic grid and costs roughly
8 s per analysed timepoint. It works from the segmentation when one is supplied and falls
back to the thresholded binary volume otherwise, printing which boundary it used — a
threshold is a cruder surface than a curated segmentation and the mesh metrics mean
subtly different things.

---

## Metrics by mode

The CSV always carries the full set for the mode; the Barcode Metrics menu only trims the
picture, so a trimmed run stays comparable with an untrimmed one.

**Shared with BARCODE 2.0 (all modes):** the binarization, intensity distribution and —
where the mode supports it — optical flow families described in [README.md](README.md).

**`xyz` renames the Change metrics** to `... Change (over Z)` and omits every flow
column.

**`xyzt` replaces the area metrics with volume counterparts** — `Maximum Island Volume`,
`Maximum Void Volume`, `Mean Island Volume`, `Total Island Volume`, and so on. These are
separate columns rather than renames, so 2D CSVs (including the published reference set)
still load unchanged.

**New families, `xyzt` only, each opt-in:**

| Family | Columns | Needs |
| --- | --- | --- |
| Surface mesh | Mesh Volume, Mesh Surface Area, Sphericity, Equivalent Sphere Radius, Mesh Height, Aspect Ratio, Mesh Volume Ratio, Solidity, Concavity | isotropic grid; a segmentation is preferred but not required |
| Curvature | Mean Curvature ⟨H⟩, Invagination Ratio, Concave Area Fraction (+ Minimum / Maximum Curvature) | the mesh family |
| Packing topology | Mean Contact Number, Contact Number SD, Hexagonal Fraction | an **instance** segmentation with integer labels, and an isotropic grid |
| Component statistics | Island Count, Island Volume SD, Island Volume Skewness, Median Island Volume | — |
| In-mask intensity | In-Mask MFI, SD, CV, Skewness, Entropy, Normalized Entropy, Fraction Above 2× Median | a segmentation |
| Intensity magnitude | Total Intensity, Mean Intensity, Intensity SD, Intensity Density (per volume) | — |
| Slice profile | Broadest Slice Index, Broadest Slice Depth, Broadest Slice Area | — |
| Range provenance | Z Range Start / End, T Range Start / End | — |
| Per-object rows | Object ID, Object Volume, Equivalent Diameter, Contact Number | an instance segmentation |

Units follow the length and time units chosen on Execution Settings — volumes, curvature
(1/length), rates (1/time) and intensity densities are all re-derived from them, so a run
in nm does not mix nm² areas with μm³ volumes.

Two notes on 3D flow specifically: **Curl** is a vector in 3D, so the metric reports the
mean magnitude ‖∇×v‖ — always positive, without the handedness the 2D Curl carries. **Mean
Flow Direction** stays the xy azimuth so it remains comparable with 2D runs, while
**Directional Spread** accounts for out-of-plane scatter.

`python scripts/run_barcode.py <path> --mode xyzt --list-metrics` prints the exact set a
given configuration will produce, without running anything.

---

## Metrics that don't apply are left out

A metric that is physically meaningless for the data you gave it does not appear as a
zero, and generally does not appear at all. A barcode is a picture: it cannot carry a
footnote explaining that one column means something different from the rest, so a
quantity that cannot be measured is dropped rather than caveated. The CSV and the barcode
are built from the same column list, so the two can never disagree about what exists.

### Dropped entirely — no column in the CSV or the barcode

**Because the mode cannot produce them.** In `xyz` there is no time axis, so no
displacement is a velocity: the whole flow family is omitted, not emitted as NaN. The
volumetric-only families (mesh, curvature, packing, component statistics, in-mask
intensity, slice profile) never advertise columns in a 2D mode, even if the switch was
set — that is silently ignored rather than raised, because one over-broad flag should not
abort a batch, and the CLI prints a note for the modes it declines.

**Because their prerequisites were not met.** A family that measured nothing contributes
no columns. This is the mechanism behind:

| Family | Left out when | Why it cannot simply be rescaled |
| --- | --- | --- |
| Packing topology | no instance segmentation, or a grid with R > 1.01 (more than 1% anisotropic) | contact is counted in voxel faces and gaps bridged by a voxel dilation; on non-cubic voxels one voxel of distance is not one physical distance, so whether a contact clears the threshold depends on its orientation |
| In-mask intensity | no segmentation | the metrics describe the inside of each object; without one there is nothing to describe |
| Minimum / Maximum curvature | the mesh family produced no curvature | they are extremes of a field that was never computed |
| Surface mesh | meshing off, or the binarized volume is empty at every timepoint | there is no surface |

Each of these prints the reason when it declines, so a run that produced fewer columns
than you expected says why in the log rather than leaving you to compare headers.

**Because you never switched them on.** The optional families are off by default so the
barcode does not widen with quantities nobody asked for.

### Present but NaN — a black cell, not a zero

Some metrics belong to the mode and belong to the run, but have no value for a particular
row. These keep their column and are written as NaN, which renders black in the barcode
(an all-NaN column gets a placeholder colour scale rather than crashing the colorbar).

The important case is **static volumetric analysis** — `xyzt` with a single timepoint.
Every Change metric compares an average over the first few analysed frames with an
average over the last few, and with one volume there is nothing to compare against, so
**Maximum Island Volume Change, Maximum Void Volume Change, Kurtosis Change, Speed
Change** and the rest are NaN. They are deliberately NaN rather than 0 or 1, both of
which would read as a real measurement of "no change"; `tests/test_volumetric.py` pins
this. Flow metrics behave the same way when the branch is on but could not run — a series
shorter than the required contiguous window of `6 × t_sigma + 1` volumes is skipped, not
approximated.

The column survives because the mode can produce it and other rows in the same run may
have real values for it; dropping it per row would make the CSV ragged. If you are
barcoding a set of static volumes and want those columns gone from the picture, hide them
explicitly: **Barcode Metrics** in the GUI, or `--hide-metric "Maximum Island Volume
Change"` on the command line. Both trim only the image — the CSV always carries the full
set for the mode, so a trimmed run stays comparable with an untrimmed one.

---

## Outputs and flags

Alongside the BARCODE 2.0 outputs (Summary CSV, Summary Barcode, per-file visualizations,
reduced data structures, Settings.yaml), BARCODE 4D can write:

- **`<name> Objects.csv`** and **`<name> Objects Barcode`** — one row per segmented
  object, pooled across every file in the run so a single colour scale spans the whole
  dataset and field-to-field differences read as bands.
- **A physical-units CSV** from the time-lapse runner, in μm / μm³ / μm·s⁻¹. The
  normalised CSV reports sizes as fractions of the analysed volume and so cannot be
  checked against an externally measured volume; this one can.
- **A fingerprint card** per analysed volume (projections, grouped metric table, the
  distributions behind the scalars) when `write_fingerprint` is on. Off by default: it is
  a per-volume report, and comparing many volumes is what the barcode is for.
- **Exported meshes** as `.OBJ`, for MeshLab / Blender / ParaView.

The barcode's rows are set by **row axis** (`auto` by default), which decides what is
being compared: many objects → object, else many timepoints → timepoint, else file. The
run prints the choice it made.

Flags 1–4 are unchanged. BARCODE 4D adds three:

| Flag | Meaning |
| --- | --- |
| **5** | The analysis covered only part of the acquired z or t range — *you* narrowed it. |
| **6** | Foreground reaches an edge of the analysed field, so the object continues outside it — *the data* is cut off, and every size, shape and curvature metric describes a truncated object. Requires the slice-profile family. |
| **7** | A mesh came back with an open boundary, making mesh volume, sphericity and the sign of every curvature unreliable for that row. |

Digits 5 and 6 are deliberately separate: one says you restricted the analysis, the other
says the data was already truncated, and only the first is recoverable by rerunning.

---
## Installation notes

Same as BARCODE 2.0 — Python 3.12+, `pip install -r requirements.txt`, `python main.py` —
with two additions the volumetric pipeline needs:

- **SimpleITK** (`SimpleITK==2.5.5`), which does the resampling.
- **iso2mesh** (`iso2mesh==0.6.5`) for surface meshing. Its CGAL executables install
  themselves on first use into `~/iso2mesh-tools/`; on an offline machine, stage them and
  point `mesh_iso2mesh_bin` at the directory (settable from YAML, deliberately not in the
  GUI — it is an install-time concern, not a per-run setting).

Input formats for the volumetric modes are TIFF and ND2.
