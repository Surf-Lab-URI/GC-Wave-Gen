# PIV Particle Matching — Output File Reference

This document describes the contents of the `.mat` output files produced
by the PIV particle matching tool. These files contain manually-selected
matching particle locations between pairs of PIV (Particle Image
Velocimetry) images, intended for use as ground-truth data when
validating automated PIV systems.

---

## 1. Background and Context

### 1.1 Image pairs

Each output file corresponds to **one pair of PIV images**, labeled A and
B, taken a short, known time interval apart. A user has manually
identified particles that appear in both frames; the recorded particle
locations in A and B together describe the displacement of each particle
between the two exposures.

### 1.2 Free-surface context

The images contain a horizontal **air–water interface** (a free surface
with waves). In each image:

- The **upper portion** is **air** — no useful particle data.
- The **lower portion** is **water** — contains the seeded tracer
  particles.
- The boundary between the two regions deforms over time due to surface
  waves, so its location is recorded per-column for each frame.

Several fields and companion files describe the location of this surface
and provide masked versions of the imagery that hide the air region
(and, optionally, a strip of water just below the surface that may
contain reflections or noise).

### 1.3 Cropped vs. original coordinate systems

The raw camera images are large, so for ground-truthing only a smaller
region of interest is used. Two coordinate systems appear in the output:

- **Original (uncropped) coordinates**: pixel coordinates in the raw
  camera image.
- **Cropped coordinates**: pixel coordinates in the cropped sub-image
  that the user actually labeled.

The transformation between them is:

    x_cropped = x_original - xc(1)
    y_cropped = y_original - yc(1)

where `xc` and `yc` are the crop bounds (see §3.7). Both coordinate
systems are stored so that the data can be re-cropped later without
loss of information.

All pixel coordinates use MATLAB's 1-based indexing convention.

---

## 2. Companion Files

Each `.mat` output file is accompanied by a set of `.tif` images saved
in the same directory (`GTImgs/` by default). All files share the same
base name: `<exp_name>-<image_pair_number>`. For example:

| File                             | Contents                                                   |
|----------------------------------|------------------------------------------------------------|
| `run01-123.mat`                  | This file — particle positions and metadata.               |
| `run01-123_imgA.tif`             | Cropped image A (no mask).                                 |
| `run01-123_imgB.tif`             | Cropped image B (no mask).                                 |
| `run01-123_imgA_mask.tif`        | Cropped image A with the original surface mask applied.    |
| `run01-123_imgB_mask.tif`        | Cropped image B with the original surface mask applied.    |
| `run01-123_imgA_altmask.tif`     | Cropped image A with the *alternate* mask applied.         |
| `run01-123_imgB_altmask.tif`     | Cropped image B with the *alternate* mask applied.         |

The "mask" zeros out the air region. The "altmask" additionally hides a
strip of water `altmask_offset` pixels deep just below the surface.

---

## 3. Output `.mat` File Field Reference

Load the file in MATLAB with:

```matlab
S = load('run01-123.mat');
```

### 3.1 `p` — Particle positions in cropped coordinates

- **Type:** `double` array
- **Size:** `[N × 2 × 2]`, where `N` is the number of matched particle
  pairs.
- **Indexing convention:**
  - First index `i`: particle pair number, `i = 1 … N`.
  - Second index: frame. `1` = image A, `2` = image B.
  - Third index: spatial axis. `1` = `x` (column), `2` = `y` (row).

So:

    p(i, 1, 1) = x position of particle i in image A (cropped coords)
    p(i, 1, 2) = y position of particle i in image A (cropped coords)
    p(i, 2, 1) = x position of particle i in image B (cropped coords)
    p(i, 2, 2) = y position of particle i in image B (cropped coords)

These coordinates correspond directly to pixel locations in the
`*_imgA.tif` / `*_imgB.tif` files. The displacement of particle `i`
between the two frames is given by the difference between its image-B
and image-A entries.

### 3.2 `p_orig` — Particle positions in original (uncropped) coordinates

- **Type:** `double` array
- **Size:** `[N × 2 × 2]` (same indexing as `p`).
- **Meaning:** Particle positions in the **original camera image** pixel
  coordinates. The same physical particle motion can be computed from
  either `p` or `p_orig` — they differ only by a constant offset
  determined by the crop bounds.

### 3.3 `np` — Number of matched particle pairs

- **Type:** scalar integer (`double`)
- **Meaning:** The number of valid, fully-matched particle pairs stored
  in `p` and `p_orig`. Equal to `size(p, 1)`. Every row `1 … np` is
  guaranteed to have non-NaN entries in both frames.

### 3.4 `surfa`, `surfb` — Water surface in cropped coordinates

- **Type:** `double` row vector
- **Size:** `[1 × W]`, where `W = xc(2) - xc(1) + 1` is the cropped image
  width in pixels.
- **Meaning:** For each column `k` of the cropped image, `surfa(k)` is
  the row index (in cropped coords) of the air–water interface in image
  A. Likewise for `surfb` in image B.
- Rows with index greater than `surf*(k)` lie below the surface (water).

### 3.5 `surfa_orig`, `surfb_orig` — Water surface in original coordinates

- **Type:** `double` row vector
- **Size:** `[1 × W_full]`, where `W_full` is the full original-image
  width.
- **Meaning:** Same as `surfa` / `surfb`, but in original (uncropped)
  coordinates. Provided so the surface can be re-projected into a
  different crop without re-running the surface detection algorithm:

      surfa = surfa_orig(xc(1):xc(2)) - yc(1);
      surfb = surfb_orig(xc(1):xc(2)) - yc(1);

### 3.6 `altmask_offset` — Alternate mask vertical offset

- **Type:** scalar integer (`double`)
- **Units:** pixels
- **Meaning:** Vertical offset (downward from the detected surface) used
  to construct the altmask images. For each column `k`, the altmask is
  `1` for rows `surf(k) + altmask_offset … end` and `0` above. In
  effect, the altmask hides the air region plus a strip of water
  `altmask_offset` pixels deep just below the surface.

### 3.7 `xc`, `yc` — Crop bounds in original image coordinates

- **Type:** `double` 1×2 vectors.
- **Meaning:**
  - `xc = [xmin, xmax]` — inclusive column range used to crop the
    original image.
  - `yc = [ymin, ymax]` — inclusive row range used to crop the original
    image.
- The cropped image spans original-image rows `yc(1):yc(2)` and columns
  `xc(1):xc(2)`, with size `[yc(2)-yc(1)+1, xc(2)-xc(1)+1]`.

### 3.8 `exp_name` — Experiment / dataset name

- **Type:** `char` row vector (string).
- **Meaning:** Name of the experiment subdirectory the source images
  were loaded from.

### 3.9 `image_pair_number` — Index of the PIV image pair

- **Type:** scalar integer (`double`)
- **Meaning:** Index of the image pair within `<exp_name>` that was
  labeled in this output file. Image pair `k` corresponds to raw-data
  files of the form:

      <exp_name>_Piv_<kkk>_a.mat   (frame A of pair k)
      <exp_name>_Piv_<kkk>_b.mat   (frame B of pair k)

  where `<kkk>` is `image_pair_number` zero-padded to a fixed number of
  digits (3 by default).