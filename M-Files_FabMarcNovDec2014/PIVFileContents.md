# PIV File Contents
1. `compVel`
2. `imSurfa`
3. `imSurfb`

## `compVel`
This struct gives the output of the traditional cross-correlation based PIV algorithm, originally designed by Fabrice Veron and colleagues. The PIV output is downsampled from the original image resolution based on the finest box size used in the PIV algorithm. Usually this is set to 4x4 pixels, so the output velocity arrays are 1/4 the dimensions of the input images. A version of the output velocity fields interpolated to the original image resolution is also provided.
- `delta_x` and `delta_z` provide horizontal and vertical pixel displacements, respectively. The z axis is positive in the upward direction **(opposite image coordinates)**
- `delta_x1` and `delta_z1` are `delta_x` and `delta_z` interpolated to the dimensions of the original images.
- `DX` is the pixel size of the input image in meters
- `DT` is the timestep for the image pair
- `dcor` strength of the cross-correlation for each location. NaN indicates that the velocity at a given location was thrown out because dcor was to small or some other quality-control threshold was not met.
- `mask` is an array of the same dimensions as `delta_x` and `delta_z` which has a value of 1 everywhere in the water and 0 everywhere in the air. It can be multiplied element-wise by `delta_x` or `delta_z` to mask off the air, where there are no valid velocities.
- `xPIV` and `zPIV` are the locations of the velocities `delta_x` and `delta_z` given in the coordinate system of the original images.
- `GS` is the grid size of the pixel displacement output in units of pixels of the original images. In other words, each cell in `delta_x` and `delta_z` represents the velocity in a box of size `GS` x `GS` in the original images


## `imSurfa` and `imSurfb`
- `surfacePIVImg` gives the vertical position of the surface in the coordinates of the PIV images.

# Results File Contents

This documents the `.mat` files produced by `FindSaveSurfacesCapillary.m` and `TMV.m`. There are two types:

- **Run results file** — `{exp_name}/Results_Surflab/{exp_name}_results.mat`, one per experimental run. Contains data for a single run at the top level.
- **Campaign results file** — `Results_Surflab/results.mat`, one per campaign. Contains data for all runs, organized as a cell array indexed by run.

Both files contain the same data; only the organization differs.

## File organization

### Run results file (top-level variables)

| Variable | Description |
|---|---|
| `Surfs` | Surface elevation time series and metadata for this run. |
| `USurf` | IR-derived surface velocity time series and derived quantities (msv98 fit, etc.). |
| `PIV`   | Per-PIV-pair time series aligned with the PIV image pairs. |

### Campaign results file (top-level variables)

| Variable | Description |
|---|---|
| `exps` | Cell array of length `length(expDirs)`, one entry per run in the campaign, ordered alphabetically by experiment folder name. |

Each `exps{ii}` is a struct with fields:
- `exp_name` — string, name of the experiment folder.
- `number_of_pair` — number of PIV image pairs.
- `Surfs`, `USurf`, `PIV` — same structs as in the run results file.

To find a particular run in the campaign file, match `exps{ii}.exp_name`.

## Coordinate conventions

Almost everything is in **image coordinates with positive-down** convention: row 1 is at the top of the image (highest point in the physical scene, above the water), and increasing row index goes downward into the water.

Exceptions:
- **`Surfs.eta`** uses **positive-up** convention (elevation above pre-flow surface).
- **`Surfs.z_msv98`** (and `PIV.z_msv98`, `USurf.z_msv98`) uses **positive-up** with `z = 0` at the surface and `z < 0` below.

Downstream direction:
- In **PIV/surface images**: left → right.
- In **IR images**: top → bottom.

All velocities are positive when pointing downstream, in units of m/s.

## `Surfs` struct

Surface detection results and timing. There are `2 * number_of_pair` surface images total (two per pair: an `a` image and a `b` image, separated by `dt_pair`).

| Field | Size | Description |
|---|---|---|
| `paths` | `[2*number_of_pair × 1]` string | Full paths to the `.mat` files for each surface image. Odd indices are `_a`, even indices are `_b`. |
| `surfs` | `[2*number_of_pair × Nx_surf]` | Surface row index (positive-down, image coords) in the scaled surface image, one row per surface image. |
| `surfsPIV` | `[2*number_of_pair × Nx_PIV]` | Same as `surfs`, but cropped to PIV image dimensions. Used as the reference row for the surface within the PIV image. |
| `pairNum` | `[2*number_of_pair × 1]` | Zero-indexed pair number. Two consecutive entries share the same `pairNum`. Matches the number in the PIV image filenames (e.g., `..._Pivsurf_000_a.mat` has `pairNum = 0`). |
| `t` | `[2*number_of_pair × 1]` | Time in seconds. Entry `2k+1` is the `a` frame at `t = k*spp`; entry `2k+2` is the `b` frame at `t = k*spp + dt_pair`. |
| `dx` | scalar | Pixel size of the surface/PIV camera in m/pixel (≈ 1/17697.69). |
| `pps`, `spp` | scalars | Pairs per second and seconds per pair. |
| `dt_pair` | scalar | Delay in seconds between the `a` and `b` images of a pair. |
| `eta` | `[2*number_of_pair × Nx_PIV]` | Surface elevation in meters, **positive-up**, referenced to the mean surface of the first 20 surface images (pre-flow surface height). |
| `x_eta` | `[1 × Nx_PIV]` | Horizontal coordinate in meters, with `x_eta(1) = 0` at the left edge of the camera field of view. |
| `IR_idx` | `[length(t) × 1]` | Index into `USurf.t` closest to each `Surfs.t(j)`. Use to look up the corresponding IR-derived surface velocity. |
| `U_msv98` | `[length(t) × length(z_msv98)]` | msv98 theoretical velocity profile at each surface-image time. Rows where `Surfs.t(j)` falls outside `[t_lf(1), t_lf(end)]` are NaN. See "msv98 profile" section below. |
| `z_msv98` | `[1 × Nz_msv98]` | Depth grid in meters, positive-up, `z = 0` at the surface, `z < 0` below. |

## `USurf` struct

IR-derived surface velocity time series and derived quantities.

Recommended velocity field for downstream use: **`usurf0`** (raw, sparse) or **`usurffilt`** (interpolated + smoothed). The accuracy of `usurfComp` and `usurf1` is uncertain.

| Field | Size | Description |
|---|---|---|
| `t` | `[N_IR-1 × 1]` | Time in seconds of each IR frame pair. |
| `IRfps` | scalar | IR camera frame rate (frames/second). |
| `IRDX` | scalar | Pixel size of the IR camera in m/pixel. |
| `IRDir` | struct array | Directory listing of the IR frame files used. |
| `usurf0` | `[N_IR-1 × 1]` | Surface velocity (m/s) from fresh-dot cross-correlation (TMVTech 0). NaN in frames where no fresh dots are available. Recommended field. |
| `usurf1` | `[N_IR-1 × 1]` | Surface velocity (m/s) from full-image edge-filtered cross-correlation (TMVTech 1). Available every frame but of uncertain accuracy. |
| `usurfComp` | `[N_IR-1 × 1]` | Composite: uses `usurf0` when fresh dots are present, otherwise falls back to `usurf1`. Accuracy uncertain. |
| `usurffilt` | `[N_IR-1 × 1]` | `usurf0` linearly interpolated over NaN gaps, then smoothed with `movmean(..., 40)`. Recommended field for a dense, smoothed velocity trace. |
| `TMVTech` | `[N_IR-1 × 1]` | Which technique the dot-presence gate selected (0 or 1) for each frame. |
| `Ndots_used` | `[N_IR-1 × 1]` | Number of fresh dots that passed the correlation threshold in each frame (0 when no dots present). |
| `corrmax0` | `[N_IR-1 × 1]` | Mean peak correlation across accepted dots for TMVTech 0. |
| `corrmax1` | `[N_IR-1 × 1]` | Peak correlation for TMVTech 1. |
| `usurfpx0`, `usurfpx1`, `usurfpxComp` | `[N_IR-1 × 1]` | Same as `usurf0`, `usurf1`, `usurfComp` but in units of pixels/frame (before conversion to m/s). |
| `corr_threshold` | scalar | Minimum peak correlation required to accept a dot's measurement. |
| `Ndots`, `dot_spacing_px`, `x_dot1`, `T_threshold` | scalars | Configuration parameters for dot detection; see `TMV.m` for details. |
| `cols`, `rows`, `rowidxs` | cell/array | Layout tables specifying which fresh dots to correlate at each phase within the laser cycle; see `TMV.m` for details. |

### Linear surface-velocity fit and msv98 setup

The msv98 profile assumes a constant surface acceleration. A linear fit is performed on `usurffilt` between 10% and 90% of the peak surface velocity.

| Field | Size | Description |
|---|---|---|
| `surfVelFit` | `[1 × 2]` | Polynomial coefficients `[A, b]` from `polyfit`, so `U_surf(t) ≈ A*t + b` in m/s. |
| `A` | scalar | Slope of the linear fit — surface acceleration in m/s². |
| `t_0` | scalar | Time in seconds at which the linear fit crosses zero (`t_0 = -b/A`). msv98 uses `t_rel = t - t_0`. |
| `uSurfVelFit` | `[length(t_lf) × 1]` | Evaluated linear fit at times `t_lf`, in m/s. |
| `surfVelFitMask` | `[N_IR-1 × 1]` logical | Which entries of `usurf0`/`usurffilt` fell in the fit window (10%–90% of peak). |
| `t_lf` | `[N_lf × 1]` | Times used in the linear fit, in seconds. |
| `t_msv98` | `[N_lf × 1]` | Same as `t_lf`. Times at which `USurf.U_msv98` is defined. |
| `IlinStartSurfVel`, `IlinEndSurfVel`, `ImaxSurfVel` | scalars | Indices into `usurffilt` for the start of the fit window, end of the fit window, and peak surface velocity. |
| `maxSurfVel` | scalar | Peak surface velocity in m/s (as identified from `usurffilt`). |
| `nu_w` | scalar | Kinematic viscosity of water in m²/s (1.004e-6). |
| `z_msv98` | `[1 × Nz_msv98]` | Depth grid, same as `Surfs.z_msv98`. |
| `U_msv98` | `[length(t_lf) × Nz_msv98]` | Intermediate msv98 profile evaluated at all `t_lf` times. This is the "master" profile that gets subsampled into `Surfs.U_msv98`, `PIV.U_msv98`, and `PIV.U_msv98PIV`. |

## `PIV` struct

Per-PIV-pair time series aligned with the PIV image pairs.

| Field | Size | Description |
|---|---|---|
| `t` | `[number_of_pair × 1]` | Time in seconds of each PIV pair (same as `Surfs.t(1:2:end)`, i.e., the time of the `a` image of each pair). |
| `pairNum` | `[number_of_pair × 1]` | Zero-indexed pair number `0 : number_of_pair-1`. Matches the number in the PIV image filenames. |
| `IR_idx` | `[number_of_pair × 1]` | Index into `USurf.t` closest to each `PIV.t(j)`. Use to look up the corresponding IR-derived surface velocity. |
| `z_msv98` | `[1 × Nz_msv98]` | Depth grid, same as `Surfs.z_msv98`. |
| `U_msv98` | `[number_of_pair × Nz_msv98]` | msv98 profile evaluated at each PIV pair time, on the `z_msv98` depth grid. NaN where `PIV.t(j)` is outside `[t_lf(1), t_lf(end)]`. |
| `U_msv98PIV` | `[number_of_pair × Nz_PIV]` | msv98 profile at each PIV pair time, **in PIV image row coordinates**. See detailed description below. |
| `U_QO` | `[number_of_pair × Nz_QOIR]` | Quadratic-optical-flow velocity profile as measured, on the `z_QOIR` grid. NaN for pairs not processed and at depths the profile does not reach. See "QO profiles" below. |
| `U_QOIR` | `[number_of_pair × Nz_QOIR]` | `U_QO` lightly smoothed and anchored to the IR surface velocity at `z = 0`. |
| `z_QOIR` | `[1 × Nz_QOIR]` | Depth grid for `U_QO` and `U_QOIR`, in metres, **positive-up**, `z = 0` at the surface, 0.1 mm spacing, extending to −20 mm. |
| `U_QOIRPIV` | `[number_of_pair × Nz_PIV]` | `U_QOIR` mapped onto PIV image row coordinates. Note this uses a **different surface reference** from `U_msv98PIV`; see below. |
| `QO_commit` | char | Git commit of the QuadraticOptical repository that produced these arrays. |
| `QO_acceptance` | char | Which screening profile was used (`baseline`, `mild`, `aggressive`). |
| `QO_window_mm` | scalar | Width of the smoothing window used for `U_QOIR`, in mm. |
| `QO_pairs_written` | `[1 × N]` | The `pairNum` values that have data; every other row is NaN. |
| `QO_written` | char | When these arrays were written. |
| `QO_note` | char | One-paragraph summary of the above. |

## `PIV.U_msv98PIV` — detailed description

This is the field to use when comparing a PIV-inferred velocity field to the theoretical msv98 profile.

**Shape:** `[number_of_pair × Nz_PIV]`, where `Nz_PIV` is the number of rows in a PIV image.

**Units:** m/s. Positive = downstream (left-to-right in the PIV image).

**Row index (first dimension):** PIV pair number. Row `j` corresponds to `PIV.t(j)` and `PIV.pairNum(j) = j-1`, i.e., the PIV image pair whose filename ends in `_{j-1:03d}_a.mat` / `_{j-1:03d}_b.mat`.

**Column index (second dimension):** PIV image *row* index. Column `k` gives the theoretical streamwise velocity at row `k` of the PIV image. Row 1 is at the top (physically highest, above the water); row indices increase going downward into the water.

**NaN entries:**
- **Rows** where `PIV.t(j)` falls outside the linear-fit window `[t_lf(1), t_lf(end)]` are entirely NaN. The msv98 model only applies during the constant-acceleration phase, so profiles outside this window are not computed.
- **Columns** with index less than `surfsPIVmean` are NaN. `surfsPIVmean = round(mean(Surfs.surfsPIV(1:20,:), 'all'))` is the mean surface row over the first 20 surface images (pre-flow surface). Columns above this row correspond to points above the water surface, where the model does not apply.

**How the mapping to PIV rows works internally:**
- The profile is first computed on the depth grid `z_msv98` (positive-up, `z = 0` at the surface).
- It's then flipped and placed in the PIV row grid so that `U_msv98PIV(n, surfsPIVmean)` corresponds to the surface (z = 0) and `U_msv98PIV(n, end)` corresponds to the deepest row of the PIV image.

### Comparing to PIV velocity fields

If your PIV code returns a velocity field on the raw PIV image grid (one value per pixel), you can compare it directly to `U_msv98PIV(j, :)` for the corresponding pair `j`.

If your PIV code returns a velocity field on a coarser interrogation-window grid (which is the more common case), you'll need to **remap `U_msv98PIV` to that grid** before comparing. This typically means averaging or interpolating `U_msv98PIV(j, :)` over the row indices spanned by each interrogation window. The exact remapping depends on your PIV code's window centers and sizes.

Only compare pairs `j` where `U_msv98PIV(j, :)` is not entirely NaN (i.e., `PIV.t(j)` falls within the msv98 validity window). Also mask out column entries that are NaN (rows above the surface) before comparing.


## QO profiles — `U_QO`, `U_QOIR`, `z_QOIR`, `U_QOIRPIV`

These come from the QuadraticOptical package, an image-only optical-flow
estimator that is independent of `compVel`: it reads only the particle images
and the detected surface, never the PIV velocities. See the repository's
`CLAUDE.md` for the method.

### `U_QO` — the profile as measured

At each depth below the **local** (instantaneous, horizontally varying)
surface, the accepted optical-flow vectors are averaged horizontally over every
interval where the method returned a value. No gaps are filled and nothing is
extrapolated: a depth with no accepted vectors is NaN.

This is "each method on all of its own data" in the package's own reports — it
does **not** require that the cross-correlation PIV also have data at the same
places, so it is the best profile the optical flow can give rather than a
like-for-like comparison with `compVel`.

### `U_QOIR` — smoothed and anchored to the IR surface velocity

Two steps are applied to `U_QO`:

1. **A moving average along the curve.** Depth and velocity are averaged over
   the same window (`QO_window_mm`, 1 mm as written), so neither axis is
   privileged. This was chosen over averaging velocity at fixed depth because
   the raw profile frequently turns back on itself in the top tenth of a
   millimetre — velocity rising with depth — which neighbouring frames do not
   show and which is therefore taken to be noise. Averaging along the curve
   pulls the end of the curve back to where it is well behaved instead of
   preserving that reversal.

   The deliberate cost: the shallowest point moves deeper, typically from about
   0.30 mm to 0.55 mm at a 1 mm window, so more of the near-surface profile is
   interpolated rather than measured.

2. **A straight line to the surface.** From the shallowest smoothed point up to
   `USurf.usurffilt` at the matching `PIV.IR_idx`, placed at `z = 0`. Nothing is
   extrapolated beyond that line.

**A caution.** On some pairs the optical flow at the top of its range comes out
*faster* than the IR surface velocity, so this line slopes the wrong way —
velocity falling as the surface is approached. On `ExpLCL_1_03` this happens on
5 of 81 pairs, all after wave onset, worst at pair 128 (22.6 cm/s against a
surface at 18.0). These are not corrected. Treat a wrong-way slope as a flag
that the near-surface optical flow on that pair is not trustworthy.

### `z_QOIR` and comparing to msv98

`z_QOIR` is 0.1 mm spacing to −20 mm, which is the resolution the profile is
actually computed at. `z_msv98` is finer (0.0565 mm, one image pixel) and
deeper (−95 mm), so the two are **not** on the same grid. To compare:

```matlab
U_msv98_on_QO = interp1(PIV.z_msv98, PIV.U_msv98(j,:), PIV.z_QOIR);
difference    = PIV.U_QOIR(j,:) - U_msv98_on_QO;
```

Both are NaN outside their validity, so the comparison is only meaningful where
both are finite — in practice the pairs before wave onset, where msv98's
constant-acceleration assumption still holds.

### `U_QOIRPIV` — and how it differs from `U_msv98PIV`

Same idea as `U_msv98PIV`: the profile placed on PIV image rows, so column `k`
is the velocity at row `k` of the PIV image, NaN above the surface.

**The surface reference differs, deliberately.** `U_msv98PIV` places `z = 0` at
`surfsPIVmean`, a single fixed row (the mean over the first 20 surface images).
`U_QOIRPIV` instead places `z = 0` at **each pair's own mean surface row**,
`mean(Surfs.surfsPIV(Surfs.pairNum == j, :))`.

The reason: `U_QO` is an average at a given depth below the *local* surface, so
re-referencing it to a fixed row would move it away from the depths it was
actually measured at. On `ExpLCL_1_03` the two references differ by 0.01 to
0.45 mm depending on the pair — comparable to the 0.55 mm gap the anchoring
line spans, so not negligible near the surface. Over the pairs where msv98 also
exists the difference is only 0.08–0.27 mm, so little comparability is lost.

If you need both on a common row axis, shift `U_QOIRPIV` by
`round(mean(Surfs.surfsPIV(Surfs.pairNum == j,:)) - surfsPIVmean)` rows.

### Coverage

Only pairs listed in `QO_pairs_written` have data; every other row is NaN.
Producing a profile requires running the full optical-flow pipeline on that
pair, which is far more expensive than the msv98 evaluation, so coverage is a
deliberate subset rather than a validity window. A pair also needs a finite
`USurf.usurffilt` at its `PIV.IR_idx` for `U_QOIR` and `U_QOIRPIV`; `U_QO`
needs only the optical flow.

## Notes on the msv98 model

The theoretical profile is from Melville, Shear, & Veron (1998), assuming laminar flow with constant surface acceleration `A`:

$$
U(z, t_{\text{rel}}) = A \, t_{\text{rel}} \left[ (1 + 2\eta^2) \, \text{erfc}(\eta) - \frac{2}{\sqrt{\pi}} \eta \, e^{-\eta^2} \right], \quad \eta = \frac{-z}{2\sqrt{\nu_w t_{\text{rel}}}}
$$

with `t_rel = t - t_0`, `z ≤ 0` below the surface, and `nu_w` the kinematic viscosity of water. The model is only valid during the linear-acceleration phase of the surface velocity, which corresponds to times in `t_lf`.