#!/usr/bin/env python3
"""Block-mean a volumetric TIFF in xy, writing a calibrated stack that needs no override.

Isotropic resampling upsamples z onto the xy grid (see
``analysis/volumetric/resample.resample_images_to_isotropic``), so a strongly anisotropic
acquisition explodes: at z 2.0 um / xy 0.13 um a 14 x 1500 x 1808 stack becomes
215 x 1500 x 1808, and the float64 FFT in ``spatial_volume_autocorrelation`` then needs
~37 GB. Binning xy first attacks both terms at once -- the lateral field shrinks by b^2,
and because the xy spacing grows to ``b * xy``, z has to be upsampled far less. At b=4 the
example above lands at 54 x 375 x 452, roughly 63x fewer voxels.

Binning xy rather than upsampling z is also the more honest route to a cubic grid here:
interpolating z from 2.0 um to 0.13 um does not recover detail the acquisition never had.
Only xy is binned for that reason -- z is already the coarse axis.

Two things are written into the output that make it self-describing, so no
``axes_override`` and no manual ``xy_step_um`` are needed on the rerun:

* **the true axis order**, as an ImageJ ZYX/TZYX hyperstack. Files that declare
  undetermined axes (tifffile's ``Q``) are rejected outright by
  ``analysis/volumetric/reader.py`` rather than guessed at; state the real order with
  ``--axes`` once here and it is baked in from then on.
* **voxel size**, with the xy spacing already multiplied by the bin factor.

    python scripts/bin_xy.py <in.tif> --axes ZYXC --channel 0 \\
        --bin 4 --xy-step 0.13 --z-step 2.0 --out <dir>
"""
from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tifffile

from analysis.volumetric.binarization import group_avg_3d
from analysis.volumetric.reader import validate_axes_override


def canonical_tzyx(array: np.ndarray, axes: str, channel: int) -> np.ndarray:
    """Reduce a labelled array to (T, Z, Y, X), selecting one channel."""
    if "C" in axes:
        index = [slice(None)] * array.ndim
        index[axes.index("C")] = channel
        array = array[tuple(index)]
        axes = axes.replace("C", "")
    if "T" not in axes:
        array = array[np.newaxis]
        axes = "T" + axes
    return np.transpose(array, [axes.index(a) for a in "TZYX"])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("path")
    parser.add_argument("--bin", type=int, default=4,
                        help="xy block-mean factor (default 4); z is never binned")
    parser.add_argument("--axes", default=None,
                        help="true axis order, one letter per dimension, e.g. ZYXC. "
                             "Required when the file declares undetermined axes.")
    parser.add_argument("--channel", type=int, default=0)
    parser.add_argument("--xy-step", type=float, required=True,
                        help="acquired xy spacing in microns (before binning)")
    parser.add_argument("--z-step", type=float, required=True,
                        help="acquired z spacing in microns")
    parser.add_argument("--out", default=None,
                        help="output directory (default: alongside the input)")
    args = parser.parse_args()

    factor = max(int(args.bin), 1)
    out_dir = args.out or os.path.dirname(os.path.abspath(args.path))
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.path))[0]

    with tifffile.TiffFile(args.path) as tf:
        series = tf.series[0]
        declared, shape = series.axes, tuple(int(v) for v in series.shape)
        array = series.asarray()

    axes = declared
    if args.axes:
        axes = validate_axes_override(args.axes, shape, os.path.basename(args.path))
        if axes != declared:
            print(f"reading axes as {axes} (file declares {declared})")
    if set(axes) - set("TZCYX"):
        raise SystemExit(
            f"{os.path.basename(args.path)}: axes {axes!r} contain letters this script "
            f"cannot place; pass the real order with --axes."
        )

    volumes = canonical_tzyx(array, axes, args.channel)
    source_dtype = volumes.dtype

    binned = []
    for t in range(volumes.shape[0]):
        # Only xy: z is the coarse axis already, and binning it would throw away the
        # little depth resolution the acquisition has.
        averaged = group_avg_3d(volumes[t], (1, factor, factor))
        if np.issubdtype(source_dtype, np.integer):
            info = np.iinfo(source_dtype)
            averaged = np.clip(np.rint(averaged), info.min, info.max)
        binned.append(averaged.astype(source_dtype))
    stack = np.ascontiguousarray(np.stack(binned))

    xy_binned = args.xy_step * factor
    single = stack.shape[0] == 1
    out_axes = "ZYX" if single else "TZYX"
    written = stack[0] if single else stack

    path = os.path.join(out_dir, f"{stem}_bin{factor}.tif")
    tifffile.imwrite(
        path,
        written,
        imagej=True,
        resolution=(1.0 / xy_binned, 1.0 / xy_binned),
        metadata={"axes": out_axes, "spacing": args.z_step, "unit": "micron"},
    )

    ratio = args.z_step / xy_binned
    print(f"  {volumes.shape} -> {stack.shape}  {source_dtype}  "
          f"{os.path.getsize(path) / 1e6:.1f} MB  -> {os.path.basename(path)}")
    print(f"\ncalibration baked in: xy {xy_binned:g} um, z {args.z_step:g} um "
          f"({ratio:.1f}x anisotropic, was {args.z_step / args.xy_step:.1f}x)")
    print(f"isotropic resampling will now take z {stack.shape[1]} -> "
          f"{round(stack.shape[1] * ratio)} slices at {xy_binned:g} um.")
    print("Clear axes_override and set xy_step_um to "
          f"{xy_binned:g} for the rerun (both are read from the file now).")


if __name__ == "__main__":
    main()
