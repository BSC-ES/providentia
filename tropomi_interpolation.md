### Motivation

Providentia should be able to compare model NO₂ with TROPOMI tropospheric NO₂ columns. Integrating the model profile and comparing it directly is not a fair comparison. A TROPOMI column depends on an assumed a priori NO₂ profile (from the TM5 model) and on the instrument's vertical sensitivity, which is often low near the surface, where most NO₂ sits. A direct comparison therefore mixes model error with retrieval assumptions.

To compare like for like, the model has to be "seen" the way TROPOMI sees the atmosphere. This is done by applying TROPOMI's averaging kernel to the model.

TROPOMI also introduces a new kind of observation in Providentia. So far Providentia has worked with hourly and 3-hourly observations, whereas TROPOMI gives sparse observations at overpass times, typically once or twice a day over a regional domain.

### Background: how TROPOMI derives a tropospheric column

TROPOMI does not measure the vertical column directly. From the spectrum it retrieves a **slant column**: NO₂ summed along the slanted, scattered path the sunlight took through the atmosphere. After the stratospheric part is subtracted, the slant column is converted to a tropospheric vertical column by dividing by the **tropospheric air-mass factor (AMF)**:

    V_trop = S_trop / M_trop

The AMF describes how much longer the effective light path is than a straight vertical one. It is built from layer-by-layer sensitivities called **box-AMFs** (`m_l`), which depend on geometry, surface albedo, surface pressure and clouds. They are combined using the shape of the NO₂ profile, which TROPOMI does not know and takes from TM5:

    M_trop = Σ m_l x_l^TM5 / Σ x_l^TM5      (tropospheric layers only)

The **averaging kernel** in the L2 file is built from the same quantities. It is given for the total column (`A_l = m_l / M`) and is rescaled to the troposphere as `A_trop,l = m_l / M_trop = A_l · M / M_trop`. Applying it to a model profile gives the column TROPOMI would have retrieved if the true atmosphere had the model's NO₂ profile. This removes the TM5 a priori from the comparison.

### Terms

- **Pixel:** one TROPOMI measurement, indexed by `scanline` (position along the orbit track) and `ground_pixel` (position across the swath).
- **Averaging kernel:** a vertical profile (34 TM5 layers) describing how sensitive one pixel's measurement is to NO₂ at each height. Every pixel has its own kernel, which is why the variable has `scanline` and `ground_pixel` dimensions. It does not describe any horizontal smoothing.
- **Air-mass factor (AMF):** the factor that converts a slant column into a vertical column for one pixel. It depends on the a priori NO₂ profile.
- **Model-with-kernel column:** the model's tropospheric NO₂ column after the pixel's averaging kernel has been applied. This is what is compared with the TROPOMI column.
- **Superob:** the average of all valid pixels in one model grid cell and one model time step.

### Approach

The rule is: **vertical in satellite space; horizontal and time in model space.**

- **Vertically**, the model profile is mapped onto TROPOMI's layers and the averaging kernel is applied there. This is the only well-defined direction. Going the other way would mean inverting the kernel, which can't be done reliably.
- **Horizontally and in time**, the final results are placed on the model grid and model time axis, so they fit Providentia's existing workflow.

The model is brought to each pixel, the pixel's kernel is applied there, and only the finished values come back to the model grid. **The averaging kernel is never interpolated or averaged.** Kernels belong to specific measurements and can change sharply between neighbouring pixels (for example, a cloudy pixel next to a clear one).

    model grid ──(1) sample the model at each pixel─────▶ pixel
                                                            │
                                             (2) apply that pixel's kernel
                                                            │
    model grid ◀──(3) superob observations and model ───────┘

### Step 1: Quality filtering

Keep only pixels with `qa_value` ≥ 0.75, the Product User Manual recommendation for most tropospheric NO₂ uses. This is done first, so no work is spent on pixels that will be discarded, and every later step uses the same set of valid pixels.

### Step 2: Sampling the model at each pixel

For each valid pixel, take a model NO₂ profile at the pixel's time and location.

**Time.** Each pixel has its own measurement time. The model is matched to it using a configurable method:

- **closest model time step**, or
- **linear interpolation** between the two model time steps on either side of the measurement time

Closest time step is generally fine for hourly output (error ≤ 30 min). For 3-hourly output the error can reach 1.5 h, which matters for NO₂ because of its strong daily cycle, so linear interpolation is recommended there.

**Space.** How the model is sampled depends on pixel size relative to model cell size. TROPOMI NO₂ pixels are about 5.5 × 3.5 km at nadir (7 × 3.5 km before August 2019) and grow toward the swath edges.

- **Pixels smaller than model cells** (most regional/global setups): use the model cell containing the pixel centre, or a bilinear interpolation. Many pixels will share the same model profile. Each still gets its own kernel in step 3, which is correct.
- **Pixels comparable to or larger than model cells** (km-scale runs): average the model profiles over the pixel footprint (`latitude_bounds`/`longitude_bounds`), weighted by the area of overlap with each cell.

### Step 3: Applying the averaging kernel at each pixel

1. **Vertical regridding:** convert the model NO₂ profile to partial columns and map them onto the 34 TM5 layers, conserving mass. The layer pressures come from `tm5_constant_a`, `tm5_constant_b` and the pixel's `surface_pressure`. Handle any difference between the model and TROPOMI surface pressure, e.g. from terrain.
2. **Tropospheric kernel:** rescale the pixel's total averaging kernel to the troposphere:
   `A_trop = A · M / M_trop`, where `M` = `air_mass_factor_total` and `M_trop` = `air_mass_factor_troposphere`.
3. **Model-with-kernel column:** sum `A_trop,l · x_l` over the layers up to and including `tm5_tropopause_layer_index`, where `x_l` is the model partial column in layer `l`.
4. **Units:** make sure model and TROPOMI columns use the same units (the L2 product uses mol m⁻²; molec cm⁻² is common in plots).

After this step, every valid pixel has two values that can be compared directly: the TROPOMI column and the model-with-kernel column.

**Equivalent alternative: rescaling the observation instead of the model.** Since the kernel is built from the AMF, applying it to the model gives the same comparison as leaving the model unchanged and rescaling the TROPOMI column with an AMF computed from the model profile:

    V_trop^new = V_trop · M_trop^TM5 / M_trop^model,   where M_trop^model = Σ m_l x_l^model / Σ x_l^model

This could be offered as an alternative output (TROPOMI columns consistent with the model's a priori), but the comparison is the same. A genuinely different extension, outside the scope of this issue, would be to recompute the box-AMFs themselves with radiative transfer, using higher-resolution surface albedo, terrain or cloud information than TROPOMI uses.

### Step 4: Superobbing onto the model grid and time axis

The per-pixel values are now averaged back onto the model grid. For each model grid cell and model time step, all valid pixels are averaged into one superob. This is done separately for the TROPOMI columns and the model-with-kernel columns, **using exactly the same pixels and weights**, so both fields have identical sampling.

- **Time step:** each pixel goes into the closest model time step.
- **Grid cell:** each pixel goes into the cell containing its centre. Optionally it can be split between cells by overlap area, which mostly matters when pixels are similar in size to cells.
- **Weights:** equal weights, or the fraction of the cell each pixel covers (configurable). Inverse-variance weighting is avoided because TROPOMI NO₂ uncertainty grows with the column, which would bias superobs low.
- **Minimum count:** superobs built from fewer than `n_min` pixels are masked in both fields. `n_min` is configurable, since the right value depends on the averaging period.
- **Pixel count:** the number of pixels in each superob is stored alongside the values.
- **Uncertainty (optional):** if propagated, only the random part of the error is averaged down. The systematic part (AMF, prior, clouds) is shared by neighbouring pixels and is kept at pixel level.

The result is a gridded field on the model time axis that is NaN outside overpass hours (typically 1–3 steps per day for a regional domain, around 13:30 local time). Model values must stay masked wherever there is no observation, so daily and monthly statistics compare the same times. Comparing overpass observations with daily-mean model values is not valid for NO₂.

**When pixels are comparable to or larger than model cells**, there is nothing to superob, since each cell receives at most a fraction of a pixel. Results should not be gridded back onto the finer model grid, because that copies one pixel into many cells and suggests a resolution the data do not have. Comparison happens in pixel space or on a coarser common grid instead.

### Validation

- Identity kernel → the model-with-kernel column equals the raw model tropospheric column
- Vertical regridding conserves the total column
- Footprint weights sum to 1
- A spatially uniform model field gives the same result under every sampling method
- A model field that is constant in time gives the same result with closest time step and linear interpolation
- Superobbing a uniform field returns that value, whatever the weights
- Kernel approach and AMF rescaling give the same model–TROPOMI ratio for each pixel
- Visual check on one orbit: TROPOMI vs model-with-kernel NO₂, per pixel and after superobbing

### Open questions

- Default time-matching method: closest time step or linear interpolation (possibly depending on the model's output frequency)?
- Superob weighting: equal weights or overlap area?
- Default `n_min` for each averaging period?
- Target grid when pixels are larger than model cells: pixel space or a coarser common grid?



# On TROPOMI NO₂ files

## 1. What the instrument / product is

TROPOMI is a **push-broom optical spectrometer** on the **Sentinel-5 Precursor
(S5P)** satellite. The NO₂ product is a **Level-2 swath product**:

- Very narrow along-track beam (~5.5 km) but a wide cross-track swath
  (112.5 km, made of **450 "ground pixels"**).
- As the satellite flies, each **scanline** is one full cross-track sweep.
- The satellite orbits roughly every ~100 min, so the same latitude is seen
  ~twice a day (a morning descending node and an afternoon ascending node).
- **A given ground pixel has its own UTC timestamp** — it is *not* one global
  snapshot per day at a single time. A day = several contiguous orbit-swaths
  (each file ~35–110 min), and a given location is observed at specific
  instants.

This is a **column retrieval** instrument: it measures light integrated along
the slant path through the whole atmospheric column and inverts it into a
**vertical column amount**, not a vertical profile. (See §5.)

---

## 2. File directory structure

Root: `/esarchive/obs/sentinel/tropomi/original_files/`

```
original_files/
├── AERAI/  AEROT/  BRO/  CHOCHO/  HCHO/  NO2/  SIF/  SO2CBR/  TCWV/
```

For NO₂:

```
NO2/
├── OFFL/          # OFFLine, fully-processed, highest quality  -> USE THESE
│   ├── v010002/ ... v020901/     # one dir per processor version
│   │   └── S5P_OFFL_L2__NO2____<t0>_<t1>_<orbit>_<chunk>_<ver>_<created>.nc
├── NRT/           # Near-Real-Time, lower confidence (v010200, v010301)
├── PAL/           # parallel / validation runs (v020301)
└── RPRO/          # reprocessed (v010202, v010302, v020400)
```

Filename fields (self-describing):

```
S5P_OFFL_L2__NO2____20251122T083442_20251122T101612_42023_03_020901_20251126T171915.nc
 └┬┘└┬┘└┬┘└┬──┘└──────────┬──────────┘└──────────┬─────────┘└┬─┘└──┬───┘└──────────┬──────────┘└─────────┬─────────┘
 S5P OFFL L2 NO2      orbit start (t0)        orbit end (t1)        orbit#  chunk   version     product-created
```

- `OFFL`/`NRTI` = processing type; `L2__NO2` = product type
- `t0`/`t1` = observation start/stop (UTC)
- `42023` = orbit number; `03` = chunk of orbit; `020901` = processor version (= dir name)

**Orbits per day:** for 2025-11-22, `OFFL/v020901` holds **4 orbit files**:
`08:34→10:16`, `10:16→11:57`, `11:57→13:39`, `13:39→15:20`. (Count varies by
day as orbit geometry shifts.)


---

## 3. What's inside a typical file (confirmed via `ncdump -h` on hub5)

Producer: KNMI. Conventions **CF-1.7** (everything lives in a **`PRODUCT`
group** — readers may need to open the group explicitly). Sample file inspected:

`.../OFFL/v020901/S5P_OFFL_L2__NO2____20251122T083442_20251122T101612_42023_03_020901_20251126T171915.nc`

Key global attributes:

- `time_reference = 2025-11-22T00:00:00Z`
- `time_coverage_start = 2025-11-22T08:56:17Z`, `time_coverage_end = 2025-11-22T09:54:40Z`
- `time_coverage_duration = PT3503.564S` (~58 min)
- **`time_coverage_resolution = PT0.840S`** (≈ 0.84 s per scanline)
- `orbit = 42023`, `spatial_resolution = "5.5 x 3.5 km2"`, `cdm_data_type = "Swath"`
- `geospatial_lat_min/max = -89.98 / 84.78`, `geospatial_lon_min/max = -180 / 180`

### Dimensions

| dim | size | meaning |
|---|---|---|
| `time` | **1** | CF placeholder — real time is per-scanline (see §4) |
| `scanline` | **4172** | along-track rows |
| `ground_pixel` | **450** | cross-track columns |
| `corner` | 4 | pixel-corner ordering for bounds |
| `layer` | **34** | TM5 vertical levels (retrieval metadata) |
| `polynomial_exponents` | 6 | |
| `vertices` | 2 | layer lower/upper bound |

### Main variables

All headline variables are `(time, scanline, ground_pixel)` = `(1, 4172, 450)`.

| Variable | dtype / units | Notes |
|---|---|---|
| **`nitrogendioxide_tropospheric_column`** | float, **mol m⁻²** | ⭐ the value of interest. `standard_name = troposphere_mole_content_of_nitrogen_dioxide`. ×6.022×10¹⁹ → molecules cm⁻² (attr `multiplication_factor_to_convert_to_molecules_percm2`) |
| `nitrogendioxide_tropospheric_column_precision` | float, mol m⁻² | standard error |
| `nitrogendioxide_total_column` / `..._stratospheric_column` | float, mol m⁻² | total & stratospheric |
| `nitrogendioxide_slant_column_density` | float, mol m⁻² | |
| `nitrogendioxide_geometric_column` | float, mol m⁻² | slant / geometric AMF |
| **`qa_value`** | ubyte, 0–100 | quality index; `scale_factor=0.01` → 0–1. **Mask values < 0.5.** `_FillValue=255` |
| `air_mass_factor_troposphere` / `..._total` | float | AMFs |
| `latitude` / `longitude` | float, degrees | **2-D, per pixel** — a swath, not a regular grid |
| `delta_time` | int, ms since `time_reference` | `(time, scanline)` — per-scanline time |
| `time_utc` | ISO-8601 string | `(time, scanline)` — same, as string |
| `solar_zenith_angle` / `viewing_zenith_angle` / azimuthes | float | |
| `ozone_column` | float, mol m⁻² | O₃ (for O₃/NO₂ correction) |
| `surface_pressure` | float, Pa | in `PRODUCT/SUPPORT_DATA/INPUT_DATA` |
| **`averaging_kernel`** | float, **`(time, scanline, ground_pixel, layer)`** | 4-D vertical sensitivity over 34 TM5 levels |
| `tm5_tropopause_layer_index` | int | `(time, scanline, ground_pixel)` |
| `tm5_constant_a` / `tm5_constant_b` | float | `(layer, vertices)` — build the level pressure grid |
| `latitude_bounds` / `longitude_bounds` | float | `(time, scanline, ground_pixel, corner)` |
| `satellite_latitude/longitude/altitude` | float | `(time, scanline)` |

There are many more ancillary / spectral-calibration variables (wavelength
calibration, processing flags, iteration counts, …).


---

## 4. How time, coordinates & levels are stored

### Time — the easy part to get wrong
- The `time` dimension is length **1** (a CF placeholder). **Do not treat it as
  "one timestep per file."**
- The actual sampling time is **per scanline**:
  - `delta_time(time, scanline)` = milliseconds after `time_reference` (local midnight)
  - `time_utc(time, scanline)` = the ISO-8601 string
- So one file carries ~4172 scanline-times spanning ~58 min, each ~0.84 s
  apart. A ground location is observed at **one specific instant** (mid-morning
  or mid-afternoon, depending on the orbit's ascending/descending node).

### Coordinates — not a regular grid
- `latitude(time, scanline, ground_pixel)` and
  `longitude(time, scanline, ground_pixel)` are **2-D arrays of pixel
  centres** — an irregular swath "strip" cutting across the globe.
- Each pixel is 5.5 km (along-track) × 3.5 km (cross-track).
- No `grid_mapping` / projection; raw geographic. Pixel corners in
  `_bounds`.

### Atmospheric levels
- The headline NO₂ product is a **column** (single integrated value per pixel),
  not a 3-D field.
- The `layer` dim (34 levels) is the **TM5 hybrid-σ model** used *inside* the
  retrieval. It appears only in `averaging_kernel` (vertical sensitivity) and
  the layer-bound metadata (`ap`, `b`, `positive="down"`). For interpolation of
  the column you use the 2-D column + QA + AMF; the layers are only needed to
  *reconstruct a profile* (see §5/§6).

---

*Generated from direct inspection of files on `hub5` via `ncdump`. Sample
file: `S5P_OFFL_L2__NO2____20251122T083442_20251122T101612_42023_03_020901_20251126T171915.nc`
(OFFL, processor v020901, orbit 42023, 4172 scanlines × 450 ground pixels).*


---
---


# Providentia Interpolation Code — Explained

> A walkthrough of the three Python files in `providentia/interpolation/` that
> interpolate a model on a horizontal grid down to the locations of surface
> observation stations.

---

## Table of contents

1. [The big picture: how the 3 files relate](#the-big-picture-how-the-3-files-relate)
2. [File 1: `interp_aux.py` — auxiliary functions](#file-1-interp_auxpy--auxiliary-functions)
3. [File 2: `experiment_interpolation_submission.py` — the orchestrator](#file-2-experiment_interpolation_submissionpy--the-orchestrator)
4. [File 3: `experiment_interpolation.py` — the worker](#file-3-experiment_interpolationpy--the-worker)
5. [Key concepts worth remembering](#key-concepts-worth-remembering)
6. [Clarification: "output resolution" vs "model resolution"](#clarification-output-resolution-vs-model-resolution)
7. [Known issues / observations](#known-issues--observations)

---

## The big picture: how the 3 files relate

```
providentia GUI / main.py (library.py: interpolate())
        |  generates a unique 6-digit job id, tees its stdout to
        |  logs/interpolation/management_logs/<job_id>.out
        v
+-----------------------------------------------+
| experiment_interpolation_submission.py        |  THE ORCHESTRATOR
|  SubmitInterpolation class                    |
|  - discovers every (model, species, network,  |
|    resolution, month) combination that has    |
|    both model AND observation data            |
|  - writes one shell command per combination   |
|  - runs them via Greasy/SLURM (HPC) or        |
|    multiprocessing (local)                    |
+-----------------------------------------------+
        |  one process per combination:
        |  python -u experiment_interpolation.py <8 args>
        v
+-----------------------------------------------+
| experiment_interpolation.py                   |  THE WORKER
|  ModelInterpolation class                     |
|  - reads the gridded model netCDF             |
|  - spatially interpolates to station points   |
|    (N-nearest-neighbour inverse-distance      |
|    weighting)                                 |
|  - temporally resamples to output resolution  |
|  - writes station time-series netCDF          |
+-----------------------------------------------+
        ^ uses
+-----------------------------------------------+
| interp_aux.py                                 |  SHARED HELPERS
|  bin radii, GHOST checks, dir/permission      |
|  utils, resampling-direction logic,           |
|  memory-bounded read-chunk sizing             |
+-----------------------------------------------+
```

### Key insight about configuration flow

The worker receives only **8 command-line arguments** (model code, model
resolution, model species, network, output resolution, year-month, species,
job id). Every *other* setting it needs (`ghost_version`, `forecast`,
`interp_n_neighbours`, `interp_spinup_timesteps`, `interp_model_downsampling`,
`interp_model_upsampling`, `interp_cleanup`, `mod_root`, `ghost_root`,
`mod_to_interp_root`, `nonghost_root`, ...) is **recovered by parsing the
management log** — which is just the submission process's captured stdout
containing the printed "Variables used for the interpolation" block
(`library.py:interpolate()` tees stdout into that file before calling
`interpolation.main()`).

---

## File 1: `interp_aux.py` — auxiliary functions (339 lines)

| Function | Purpose |
|---|---|
| `get_model_bin_radii(model_name)` | Returns MONARCH's 8 aerosol bin edge radii (0.1 to 10 um) and particle densities (2500/2650 kg/m3). Returns `(None, None)` for any other model. |
| `get_aeronet_model_bin(...)` | Finds which model bin contains a given AERONET bin radius (via `np.searchsorted`); returns bin index, rmin, rmax, density. |
| `get_model_to_aeronet_bin_transform_factor(...)` | `1/(ln(rmax)-ln(rmin))` for MONARCH — assumes mass is uniformly distributed in log-radius within a model bin, to convert model bin mass to AERONET's dV/dlnR format. |
| `check_for_ghost(network_name)` | A network name **containing "/"** (e.g. `nasa-aeronet/oneill_v3-lev15`) is non-GHOST; a plain name is GHOST. |
| `check_directory_existence(...)` / `set_file_permissions_ownership(...)` | BSC HPC housekeeping: walk a path creating missing dirs, then `chmod 770` and `chgrp bsc32` (via `os.system`). |
| `findMiddle(len)` | Middle index (odd -> int, even -> pair). Used for the rotated-pole southern-hemisphere workaround. |
| `get_temporal_resolution_hours(res)` | Maps resolution strings to hours (`hourly`=1, `3hourly`=3, `6hourly`=6, `daily`=24, `monthly`=720). |
| `get_resampling_direction(in, out)` | Returns `"downsampling"` (input finer than output), `"upsampling"` (coarser), or `None` (equal). |
| `get_read_chunk_timesteps(y_N, x_N, in_res, out_res, ...)` | **Memory management**: computes how many raw timesteps may be read at once so the (y,x) grid slab stays under a ~256 MiB budget. For downsampling it rounds *up to a whole multiple of the output period* (e.g. 24 hourly steps per daily output) so an aggregation window is never split across two reads. Returns `None` (unbounded) for upsampling. This function is shared between the worker (which uses it to actually chunk reads) and the submission (which uses it to *predict* each job's memory use). |
---

## File 2: `experiment_interpolation_submission.py` — the orchestrator (1757 lines)

### `SubmitInterpolation.__init__(**kwargs)`
1. Stores command-line arguments, starts a timer.
2. Sets up log directories (`logs/interpolation/arguments`, `greasy_logs`, `interpolation_logs`).
3. Initialises `ProvConfiguration` and loads the config file (`.conf`), supporting multiple **sections** (each a separate interpolation batch).

### `run()` — per section
1. Merges section options with command-line overrides (with special handling of `n_cpus` explicit vs. estimated).
2. Validates parameters, prints all variables (this printout is what ends up in the management log read later by the worker).
3. Sets SLURM QOS (`gp_bsces` on MN5, `bsc_es` elsewhere).
4. Calls `gather_arguments()`.
5. Chooses execution backend:
   - **Greasy installed & not forced to multiprocessing** -> Greasy/SLURM path.
   - Otherwise -> **multiprocessing** path (local machines).

### `gather_arguments()` — the discovery engine

This is the heart of the submission. It builds `self.arguments`, one string per job:

```
prov_mod_code model_temporal_resolution mod_speci_to_process network
              temporal_resolution_to_output yearmonth speci_to_process slurm_job_id
```

Step by step:

1. **Expands wildcards**: `network == ["*"]` -> all networks (`get_all_networks()`); `experiments == {"*": "*"}` -> all models; `resolution == ["*"]` -> all resolutions; `species == ["*"]` -> all species.
2. **For each model id** `model-grid_type-ensemble` (skipping "gridded" models — those aren't interpolated to stations): locates the model directory via `settings/interp_models.yaml` paths (HPC) or `mod_to_interp_root` (local).
3. **For each output resolution**, consults `settings/internal/temporal_resolution_map.yaml` for the *priority list of model resolutions* to try (see [Clarification](#clarification-output-resolution-vs-model-resolution) below). If the user explicitly set `model_resolution`, that list overrides the default map.
4. **For each species** in that priority order (stops at the first resolution where the species exists):
   - Handles `@` species pairs (e.g. `sconco3@t2`: interpolate model **sconco3** against **t2** observations).
   - Skips duplicates already queued for the same model/species/output resolution.
   - Handles **species mapping** via `settings/mapping_species.yaml` (e.g. `od550aero` -> `od550du`), including 4-D binned size-distribution variables (`vconcaerobin*`) where the AERONET bin radius must lie within the model's bin extents.
   - Builds `searched_paths` (for the "we searched here and found nothing" diagnostic message).
5. **For each network**: globs observation files under `ghost_root/<network>/<ghost_version>/<res>/<species>/` (GHOST) or `nonghost_root/<network>/<res>/<species>/` (non-GHOST). Skips if none.
6. **Globs model files**:
   - **Ensemble stats** (non-digit ensemble tag): `.../ensemble-stats/<species>_<ens>/...`
   - **Ensemble member**: `.../<species>/...` dropping `_an.nc` analysis files; detects whether filenames carry member numbers; `allmembers` -> process every member; member number must exist; no member numbers -> tagged as `000`.
7. **Filters obs and model files** to the configured `start_date`–`end_date` (via `file_in_date_range`, which handles monthly/daily filename dates).
8. **Intersects the yearmonths** present in both the obs files and model files — only months with data on both sides get a job.
9. **For each intersecting yearmonth**: appends the argument string, records the expected output-log root, deletes stale logs from previous runs.
10. Finally `random.shuffle(self.arguments)` — mixes heavy and light jobs so parallel workers finish evenly.

### Greasy/SLURM path
- `create_greasy_arguments_file()`: splits the argument list into chunked `.txt` files (`interp_chunk_size` tasks each, at most `interp_job_array_limit` files — extra arguments are spread evenly, remainder first). Each line is `python -u .../experiment_interpolation.py <args>`. A `.grz` file lists all chunk files.
- `create_slurm_submission_script()`: writes a bash SBATCH script — 1 node, `--ntasks` = simultaneous tasks, 48 h limit, a **job array** (one array task per chunk file), QOS, `--account=bsc32` on MN5/Nord4; exports `GREASY_NWORKERS=$SLURM_NPROCS`; uses `awk` to select the chunk file for the array task id; runs `greasy $argument_file`.
- `submit_job_greasy()`: `sbatch` (retrying every 60 s on failure), polls `squeue` every 10 s until the job leaves the queue, then inspects every task's output log file. The log filename encodes the outcome: `..._<code>.out` where **0 = success, 1 = caught error, 2 = uncaught error**. For successes it reads the runtime from the last line of the log and prints a summary (processing vs. queueing vs. overhead minutes); otherwise it lists failed/unfinished tasks.

### Multiprocessing path (local)
- `submit_job_multiprocessing()`:
  - `guess_peak_RSS_per_worker()` — predicts each job's peak memory by opening every candidate model file, reading the variable's dims/dtype, computing the chunk size with `get_read_chunk_timesteps()` (the same function the worker uses), taking the **largest single chunk** across the job's files (only one is resident at a time), then inflating: `payload * 1.5 (array overhead) * 3.0 (temporary copies) + process overhead + HDF5 cache`.
  - `guess_pool_workers()` — `min(75% of physical cores, available RAM / per-worker estimate)`.
  - Runs serially if 1 CPU, else a `multiprocessing.Pool` with `imap_unordered(self.resource_safe_job, commands)`.
  - Afterwards, checks the same `_<code>.out` logs and prints the summary.
- `resource_safe_job(cmd)` — adaptive throttle with **hysteresis**: samples CPU/RAM/swap every second; 3 consecutive overloaded samples pause submissions, 3 healthy samples resume (with lower exit thresholds than enter thresholds); swap > 95% -> 30 s sleep; hard 120 s max pause to avoid deadlock; random 0–5 s stagger before launch.
- `run_command(cmd)` — `subprocess.run`s the worker command, printing errors.

---

## File 3: `experiment_interpolation.py` — the worker (2113 lines)

Entry point (`__main__`) reads 8 argv values into `submit_args`, then runs this pipeline **in order**:

```
ModelInterpolation(submit_args)          # setup: find files, config, forecast info
   -> get_model_information()            # grid dims, coords, sanity checks
   -> create_grid_domain_edge_polygon()  # domain outline polygon (shapely)
   -> get_observational_objects()        # stations, lon/lat, units
   -> get_conversion_factor(...)         # model units -> obs units
   -> n_nearest_neighbour_inverse_distance_weights()   # * spatial weights
   -> get_monthly_model_data()           # * read + subset + temporal resample
   -> write_netCDF()                     # * apply IDW weights, write output
   -> cleanup()                          # optionally delete raw model files
   -> create_output_logfile(0, ...)      # success log
```
(with `try/except` around everything writing a process-code-2 log on uncaught errors).

### Step 1 — `__init__`: environment setup
- Splits `prov_mod_code` into `experiment/grid_type/ensemble`; `ensemble.isdigit()` -> ensemble-member run.
- Handles `@` species pairs (`sconco3@t2` -> model species vs. obs species).
- **Parses the management log** (`management_logs/<job_id>.out`) to recover the ~12 config variables not passed via argv (handling bracketed lists that were split across tokens, and literals `true/false/none/[]`).
- Loads the species reference (`settings/species.yaml`) + GHOST-version overrides -> gets the **GHOST extreme lower/upper limits** for the species.
- Locates the model dir, the **observation file** for the month (GHOST or non-GHOST layout), and (for `@` species) the obs file of the *other* species for units.
- Globs the **model files** for the month (ensemble member vs. ensemble-stats patterns, `_an.nc` filtering, member-number matching with fallback).
- **Forecast handling**: scans files for the max number of complete forecast days (`n_timesteps // TIMESTEPS_PER_DAY[res]`); <= 1 -> forecast disabled. Monthly chunks or monthly resolution with forecast -> terminate.
- If the first file starts at a non-zero hour or forecast is on, prepends files from the **previous month** (the last one, or the previous `forecast_days(+1)` daily files for forecasts) so early-month timesteps are covered.

### Step 2 — `get_model_information()`: grid metadata
Loops over model files until one reads cleanly (corrupt files are skipped; all corrupt -> skip month):
- Reads `units` and `grid_mapping` attributes.
- Determines variable dimensionality: **3-D** (time, y, x) / **4-D binned** (`vconcaerobin*`: time, bin, y, x) / **4-D vertical** (time, z, y, x).
- For vertical variables: validates the Z dim name (`lev/z/alt/height/level`) and uses its `positive` attribute (`up`/`down`) to find the **surface level index** (with an `interp_reverse_vertical_orientation` override).
- Validates X/Y dim names (`lon`/`x`, `lat`/`y`), reads the 2-D lon/lat **grid-centre coordinates** (from the variable's `coordinates` attribute), and range-checks them (rejects 0-180 colatitude-looking latitudes).
- **`shift_lon`**: if longitudes span past 180 degrees (0-360 convention), shifts to -180...180.
- **`order_lon`/`order_lat`**: if the native x/y axes aren't strictly increasing, argsorts and reindexes (1-D for geographic `crs` grids, 2-D reindexing for projected grids). Decided from the *native* x/y axes, not the derived lon/lat centres (which can look non-monotonic on curvilinear grids legitimately).
- Final monotonicity check (catches duplicate/NaN coordinates that sorting can't fix).

### Step 3 — `create_grid_domain_edge_polygon()`: domain outline
- `crs` -> **regular grid**: edges are centre +/- half the mean resolution, concatenated into a ring (left + top + right + bottom), handling reversed axes. The 1-D centre lons/lats are also `meshgrid`ed into 2-D here.
- `rotated_pole` / `Lambert_conformal` -> **non-regular grid**: reads the projection parameters; for rotated-pole grids whose domain centre is in the southern hemisphere, applies a `central_rotated_longitude = 180` workaround. The edge ring is then transformed from the projected CRS to plain lon/lat using **cartopy**.
- Wraps the ring in a **shapely `Polygon`** (`model_grid_outline_poly`).

### Step 4 — `get_observational_objects()`: stations
- Reads obs units (from the obs file; from the *other* species' obs file for `@` cases; from GHOST standards if no file).
- Reads station references (GHOST: `station_reference`; non-GHOST: tries `station_reference`/`station_code`/`station_name`, handling 2-D char arrays).
- Drops padding `"nan"` stations and stations with non-finite lon/lat -> `obs_lons`, `obs_lats`, `station_references`.

### Step 5 — unit conversion
`get_conversion_factor(mod_units, obs_units, species_reference)`; a string return means an error -> log & exit.

### Step 6 — `n_nearest_neighbour_inverse_distance_weights()`: the spatial interpolation weights
1. Point-in-polygon test of each station against the grid outline (shapely `contains`) -> `obs_inside_model_grid`.
2. Converts **all** station and grid-cell-centre lon/lat (alt = 0) to **ECEF X/Y/Z metres** (pyproj, WGS84) — so distances are true 3-D great-circle-ish distances rather than naive degree distances (1 degree of longitude varies with latitude).
3. Builds a **scipy `cKDTree`** over the grid centres and queries the **N nearest neighbours** per station (`workers=-1` on scipy >= 1.6).
4. Clamps distances < 1 m to 1 m (avoids divide-by-zero), takes reciprocals -> **inverse-distance weights**; zeroes the weights of stations outside the model domain.
5. Converts flat indices -> (row, col) and produces `subset_rows`/`subset_cols` — the flattened per-station neighbour gridcell indices. **This is the memory trick**: later, only these gridcells are ever read from the model files, never the full grid.

### Step 7 — `get_monthly_model_data()`: read + temporal resample
- Builds the month's output time axis (numeric `yearmonth_time` + datetime `yearmonth_dt`) for hourly/3-hourly/6-hourly/daily/monthly output (with pandas-version compatibility for `freq="h"` vs `"H"` etc.).
- Allocates `monthly_model_data` of shape `(time, [forecast_days], n_stations, n_neighbours)` float32 — **only the neighbour gridcells**, not the full grid.
- Computes `read_chunk_timesteps` (the memory-bounded chunk size from `interp_aux`).
- For binned species: finds the model bin matching the AERONET bin radius + the log-radius transform factor.
- Per model file (try/except; corrupt files are logged and skipped):
  - Parses the date from the filename (yyyymm / yyyymmdd / yyyymmddhh); converts the `time` variable to datetimes (`num2date`, with a special case for "months since" units).
  - Checks `interp_spinup_timesteps` < file length; spinup timesteps are **excluded** from the valid indices.
  - Forecast: valid timestep indices per forecast day; otherwise: indices within the target month.
  - **Chunks the read** (at most `read_chunk_timesteps` at a time). Per chunk:
    1. Reads the data slice (bin index for binned vars — converted with `1e6 * data / rho_bin` and the bin transform factor; `z_index` for vertical; plain otherwise).
    2. Multiplies by the **unit conversion factor**; sets values outside the GHOST extreme limits to NaN.
    3. Reorders axes if needed (`order_lon`/`order_lat`).
    4. **Subsets to the station neighbour cells**: `read_data[..., subset_rows, subset_cols]` -> `(time, point)`.
    5. Wraps in an xarray `DataArray` and **resamples**:
       - *Downsampling* (e.g. hourly -> daily): `mean` or `median` per output period (`interp_model_downsampling`).
       - *Upsampling* (e.g. daily -> hourly): extends the last timestamp to cover its full period, reindexes to the output frequency with forward-fill (`"fill"`) or leaving NaN gaps (`"gaps"`) (`interp_model_upsampling`).
    6. Maps the resampled times to positions in the month's time axis (offset by `forecast_day` days for forecasts) and writes into `monthly_model_data`.
- If every file failed -> error log & exit.

### Step 8 — `write_netCDF()`: apply weights, write output
- Output path: `mod_root/<ghost_version>/<prov_mod_code>/<output_resolution>/<species>/<network>/`, file `<species>_<yyyymm>.nc`, NETCDF4, with BSC metadata (institution, creator, title describing the IDW interpolation performed).
- Dimensions: `station`, `time`, `model_longitude`, `model_latitude`, `grid_edge` (+ `forecast_day` if forecast).
- Variables: time (in hours/days/months since month start), `station_reference` (variable-length strings, GHOST attributes copied over), per-station `longitude`/`latitude`, 2-D `model_centre_longitude/latitude`, grid edge lon/lat, and the data variable `<species>` (float32, `station x time [x forecast_day]`).
- **Per station — the actual interpolation**:
  - If all weights are 0 (station outside the model domain) -> all NaN.
  - Otherwise: take the station's `(time, neighbours)` slice of `monthly_model_data`, **mask non-finite neighbours**, and compute `np.ma.average(data, weights=inverse_dists, axis=-1)` — i.e.

    ```
    v_station = ( sum_i (v_i / d_i) ) / ( sum_i (1 / d_i) )
    ```

    over the N nearest grid cells, with NaN cells excluded from both numerator and denominator.
- Post-processing: compresses the file in place with **`ncks` (NCO)** at deflate level 1; applies `chmod 770`/`chgrp bsc32` on HPC; on Nord4, additionally mirrors the file to `/esarchive/recon/prov_interp/...`.

### Step 9 — `cleanup()` and logging
- If `interp_cleanup`: deletes the raw (non-interpolated) model files that were consumed.
- `create_output_logfile(code, text)` writes `.../<yearmonth>_<code>.out` (0/1/2) and `sys.exit()`s — this is the file the submission later polls to decide success/failure and to read runtimes from.

---

## Key concepts worth remembering

1. **The "interpolation" is N-nearest-neighbour inverse distance weighting (IDW)** — spatially it's a weighted average of the N closest grid-cell *centres* (default N configurable via `interp_n_neighbours`), using true 3-D ECEF distances. It is *not* bilinear or conservative remapping.
2. **Temporal "interpolation" is resampling**: mean/median when aggregating down; forward-fill or gap-NaN when going up.
3. **Two memory strategies** working together: (a) only the neighbour gridcells around stations are ever stored (the `subset_rows`/`subset_cols` trick), and (b) raw file reads are chunked to a ~256 MiB budget aligned to whole resampling periods. The submission script reuses the exact same chunk logic to *predict* job memory before launching.
4. **Robustness is pervasive**: corrupt-file skipping, per-file try/except, extensive grid-metadata validation (dimension names, monotonicity, coordinate ranges), pandas/cftime/pyproj/scipy version compatibility branches, and the 0/1/2 exit-code logging convention that ties worker outcomes back to the orchestrator.
5. **Ensembles and forecasts** add extra dimensions: member selection by filename parsing, ensemble-stats directories, forecast-day indexing with spinup exclusion, and pulling previous-month files to cover month boundaries.

---

## Clarification: "output resolution" vs "model resolution"

> A common point of confusion. The code talks about two *different* things both called "resolution":

- **Output resolution** (`temporal_resolution_to_output`) = what the user wants the **final station time-series** to be, e.g. **daily**.
- **Model resolution** (`model_temporal_resolution`) = the resolution at which the **raw model files happen to be stored on disk**.

### Why would a model have more than one resolution?

Because the model's **post-processing / archiving step saves its output in several resolutions at once** in different subdirectories. The Providentia file layout is:

```
mod_dir/<model>/
  <grid_type>/
    hourly/
      od550du/
        od550du_20230101.nc      <- same model, stored hourly
    daily/
      od550du/
        od550du_202301.nc        <- same model, ALSO stored daily
    monthly/
      od550du/
        od550du_202301.nc        <- same model, ALSO stored monthly
```

So a single model run's data can be available at hourly, daily AND monthly. The interpolation code can pick whichever stored resolution is most convenient to work from, then resample to the requested output resolution.

### How the priority list works

Suppose the user wants the output at **daily** resolution. The code looks up `settings/internal/temporal_resolution_map.yaml["daily"]`:

```yaml
daily:
  - daily              # 1st: prefer files already stored at daily (exact match, no resampling needed)
  - hourly             # 2nd: if no daily files exist, resample hourly -> daily (downsampling, cheap & accurate)
  - 3hourly
  - 6hourly
  - monthly
  - hourly_instantaneous
  - 3hourly_instantaneous
  - 6hourly_instantaneous
```

It walks this list in order and uses the **first resolution for which model files actually exist**. This means:

- If the model is stored at daily -> use daily directly (no resampling).
- If the model is stored only at hourly -> use hourly and downsample to daily.
- If the model is stored only at 3-hourly -> use that, etc.

### Why "finer first"? Why "instantaneous vs non-instantaneous"?

The ordering within the list encodes a preference for **the cleanest resampling operation**:

- **Exact match first** (`daily` for a daily output) — no resampling at all.
- **Finer resolutions next** (`hourly`, `3hourly`, `6hourly`) — downsampling (many -> few) via mean/median is unambiguous and physically sensible. These come before coarser ones (`monthly`) because upsampling (few -> many, e.g. monthly -> daily) is lossy: you'd be fabricating intra-month variation that doesn't exist, so it's a last resort.
- **Instantaneous vs. non-instantaneous**: "non-instantaneous" values are period means (e.g. an hourly average over the hour), while "instantaneous" values are snapshots at a point (e.g. exactly at the hour). The code prefers to resample from a value *of the same type* as the target. So for a non-instantaneous daily output, it tries `daily` first, then the non-instantaneous finer resolutions, and only as a last resort would it use instantaneous data. That's why `daily`'s list ends with the three `*_instantaneous` entries after the plain ones.

### Can the user override this?

Yes — the `model_resolution` config option. If the user explicitly sets `model_resolution`, that list is used verbatim instead of the default priority map:

```python
resolutions_to_keep = (
    self.model_resolution
    if self.model_resolution
    else temporal_resolution_map[temporal_resolution_to_output]
)
```

### In short

- **"Output resolution"** = target resolution of the result (what the user wants).
- **"Model resolution"** = which stored subdirectory the raw model files live in.
- A model's data can be stored at multiple resolutions on disk; the priority list just tells the code **which stored resolution to prefer** when the user's exact output resolution isn't available, so it can then resample to the target.

---

## Known issues / observations

- **`self.model_name` is never assigned** (worker file, lines 1249 & 1252): the binned-species branch of `get_monthly_model_data()` calls `get_aeronet_model_bin(self.model_name, ...)`, but `self.model_name` is never set anywhere in the class (the constructor sets `experiment_to_process`, `grid_type`, `ensemble`). If a `vconcaerobin*` binned size-distribution species were ever processed, this would raise an `AttributeError`. Because the whole read loop sits inside a `try/except` that logs "File ... is corrupt. Skipping.", the failure would be silently misattributed to file corruption. It should probably be the model *type* (e.g. the key in `settings/interp_models.yaml`, such as `"monarch"` — which is what `get_model_bin_radii` actually expects) rather than the experiment id. The equivalent code in the submission file correctly uses `model_type` (line 334), which supports this reading.

---
---

# Generalisation plan — applying the TROPOMI recipe to the Providentia interpolation code

> **Status: design only — no code has been changed.** This section maps the 4-step
> recipe at the top of this file onto the existing `providentia/interpolation/`
> code (`interp_aux.py`, `experiment_interpolation_submission.py`,
> `experiment_interpolation.py`) and specifies the new functions, classes and
> configuration that would be needed to implement it. Line references point at
> the code as it currently stands.

## A. The one thing that changes the whole design

Every existing interpolation job interpolates the **model down to stations**:
stations are the *target* and the model grid is the *source*, and the answer is a
per-station time-series (`station × time`).

The TROPOMI recipe runs the **opposite** direction and produces a *gridded*
result:

- **TROPOMI pixels are the "targets"** you first work in (sample the model there,
  apply the pixel's kernel).
- **The model grid + model time axis are the final destination** — step 4 superobs
  the per-pixel values *back onto* the model grid.
- The answer is **gridded fields on the model time axis** (a model-with-kernel
  column, the TROPOMI column, a pixel count, both NaN outside overpass hours).

So this is not a re-skinning of `ModelInterpolation`. The cleanest approach is a
**parallel worker path** that reuses the *reusable* existing machinery but has
its own class and its own discovery/output logic. The rule from the recipe that
drives everything: **"vertical in satellite space; horizontal and time in model
space."** The kernel is *never* interpolated or averaged — it is applied per
pixel, at the model profile sampled for that pixel.

What *does* transfer directly:
- the **job discovery / orchestration skeleton** (one process per
  model×species×resolution×month, Greasy/SLURM or multiprocessing, 0/1/2 log
  codes) — the TROPOMI jobs can slot into the same runner;
- the **management-log config-recovery pattern** in the worker `__init__`
  (line 135–177) and the 8-argument argv contract (line 2046–2054);
- the **ECEF-distance + `cKDTree` nearest-neighbour machinery**
  (`n_nearest_neighbour_inverse_distance_weights`, line 1572) — the same idea
  ("build a tree over model grid centres, query each pixel") is exactly how you
  pick each pixel's model cell, except the *pixels* are queried instead of the
  *stations*;
- the **memory-bounded chunked read** pattern (`get_read_chunk_timesteps`,
  line 1226) for the model file reads;
- the **4-D vertical-variable handling** in `get_model_information`
  (line 557–594) — already detects `(time, z, y, x)`, validates the Z dim name
  and reads its `positive` attribute. This is the hook for reading full NO₂
  *profiles* (the existing code only ever used `z_index` to grab the *surface*
  level; the TROPOMI path needs *all* levels).

What breaks:
- `get_observational_objects` (line 995) assumes GHOST **stations**
  (`station_reference`, `longitude`, `latitude` per station). TROPOMI has no
  station file — the "observation" is the orbit swath itself.
- The **obs-file globbing** in the submission (line 570–593) hard-codes two
  layouts, both of which are `…/<network>/<res>/<species>/` station-file
  layouts. TROPOMI files live at
  `…/tropomi/original_files/NO2/OFFL/<version>/S5P_…<t0>_<t1>_<orbit>…nc`
  (orbit files, no per-station file, no `<res>` folder).
- The **output** (`write_netCDF`, line 1674) writes a per-station netCDF.
  TROPOMI needs a gridded field on the model grid + model time axis.
- The **temporal_resolution_map priority list** does not apply — there is no
  "output resolution" to resample to; the output time axis *is* the model's own
  time axis (step 4), and the only time operation is "put each pixel in the
  closest model time step."
- The **IDW averaging** (`np.ma.average` over `inverse_dists`) is the wrong
  *final* operator — the final operator is a **superob** (same pixels/weights
  for obs and model), not nearest-neighbour blending to a point.


## B. New module: `tropomi_aux.py` (suggested home in `providentia/interpolation/`)

Pure, testable helpers — no netCDF orchestration. Mirrors how `interp_aux.py`
holds the model-bin helpers, AERONET mapping, `check_for_ghost`, etc.

| Function | Purpose | Notes |
|---|---|---|
| `parse_tropomi_filename(path)` | → dict `{processing, product, t0, t1, orbit, chunk, version, created}` | Parse `S5P_OFFL_L2__NO2____<t0>_<t1>_<orbit>_<chunk>_<ver>_<created>.nc`. Drives file discovery & date filtering. |
| `find_tropomi_files(root, start, end, processing="OFFL", version=None)` | Glob orbit files, return a list sorted by `t0`. If `version=None`, pick the newest `v*` dir. | Replacement for the obs-file glob in the submission. |
| `read_tropomi_orbit(file, group="PRODUCT")` | Open the CF `PRODUCT` group, read exactly the needed variables, apply `scale_factor`/`_FillValue`, broadcast the length-1 `time` dim, and build the **per-pixel measurement time** array from `delta_time` + `time_reference`. Returns a flat per-pixel struct/array: `lat, lon, time, qa, column, ak[...layer], amf_total, amf_trop, surf_press, tropo_layer_index, lat_bounds, lon_bounds`. | The `group="PRODUCT"` handling is the single most error-prone read; centralising it here avoids repeating it. |
| `tm5_level_pressure_edges(tm5_a, tm5_b, surface_pressure)` | Build the 35 hybrid-σ pressure edges (Pa) for 34 layers: `p_edge = a + b·ps`, edges at `vertices 0..34`. Per pixel (or broadcast). | `tm5_constant_a/b` are `(layer, vertices)`; `surface_pressure` is per-pixel. |
| `profile_to_partial_columns(model_mixing_ratio, model_p_edges)` | Integrate each model level's amount to a **partial column** (mol m⁻²) per model level. | Units must be mol m⁻² (see §G units note). |
| `regrid_profile_conservative(partial_cols, model_p_edges, tm5_p_edges)` | Map model partial columns onto the 34 TM5 layers, **mass-conserving** (split a model layer that straddles a TM5 edge by the pressure overlap of the two sub-intervals). | The heart of step 3.1. Must conserve the total column (validation check #2). |
| `rescale_kernel_to_troposphere(ak_total, amf_total, amf_trop, tropo_layer_index)` | `A_trop,l = ak_total,l · M / M_trop` (M=`air_mass_factor_total`, M_trop=`air_mass_factor_troposphere`), kept only for layers `≤ tropo_layer_index`. | Step 3.2. Guard `amf_trop>0` and finite AMFs. |
| `model_with_kernel_column(partial_cols_tm5, A_trop, tropo_layer_index)` | `Σ_{l≤tropo} A_trop,l · x_l`. | Step 3.3. |
| `amf_rescale_observation(column, amf_trop_tm5, partial_cols_model_tm5)` | **Alternative** (step 3, "equivalent"): `column · M_trop^TM5 / M_trop^model`. | Offered as an optional second output. |
| `superob(pixels, time_index, cell_index, weights=None, n_min)` | Bin per-pixel values into `(model_timestep, model_cell)`, averaging with the **same** pixels/weights for obs & model; return value grid, count grid, and mask cells with count `< n_min`. | Step 4. Vectorise with `np.add.at` / pandas `groupby`; keep identical index arrays for both fields. |
| `footprint_overlap_weights(pixel_bounds, model_cell_bounds)` | For the "pixels comparable/larger than cells" case: fraction of each model cell covered by a pixel (shapely intersection / cell area). | Step 2.3 & step 4. Optional. |
| `closest_or_linear_time(model_times, pixel_times, mode)` | Per pixel, the closest model index **and** the two bracketing indices + weight for linear interpolation. | Step 2.1. |

## C. New worker class: `TropomiInterpolation` (in `experiment_interpolation.py` or a new `experiment_interpolation_tropomi.py`)

Follows the existing worker's lifecycle exactly so the submission/Greasy/logging
machinery is unchanged: `__init__` → `get_model_information()` →
`get_tropomi_objects()` → `sample_model_at_pixels()` → `apply_kernels()` →
`superob_onto_grid()` → `write_netCDF()` → `cleanup()` →
`create_output_logfile(...)`.

### `__init__` (mirror of `ModelInterpolation.__init__`, line 71)
- Parse the **same 8 argv** (line 2046–2054) so the submission command line is
  identical. `network_to_interpolate_against` will be a TROPOMI tag (e.g.
  `tropomi` / `sentinel5p-tropomi`).
- **Route by network type**: `check_for_ghost` (interp_aux.py:94) currently returns
  True/False from the presence of `/`. A TROPOMI tag must route to *this* class
  instead — either add a third branch (`check_for_satellite_swath`) or detect a
  `tropomi` prefix. (Decision, §G.)
- Reuse the **management-log config recovery** (line 135–177), extended with the
  new TROPOMI variables in §E.
- No GHOST station file; instead call `find_tropomi_files(...)` to collect the
  orbit files for the month (filtered by `start_date`–`end_date` via the
  `t0`/`t1` in the filename, the same `file_in_date_range` idea the submission
  uses at line 751).
- **Model files**: identical logic to `ModelInterpolation.__init__` — glob the
  3-D NO₂ model files for the month (the vertical branch of
  `get_model_information`). Forecast handling is *not* needed (TROPOMI overpass
  times are fixed, no forecast-days dimension).

### `get_model_information` (extend, do not replace)
- Reuse the **4-D vertical branch** (line 557–594): it already finds the Z dim,
  validates its name, and reads `positive`. Keep that.
- **New requirement**: also read the **model vertical coordinate** (hybrid-σ
  `a`/`b`/`p_sfc` or a pressure/height level variable) and the model
  **surface pressure** variable, because step 3.1 needs the model's own level
  pressures to build model partial columns and to align terrain surface pressure
  with TROPOMI's per-pixel `surface_pressure`. The current code only stored
  `z_index` (the *surface* level index, line 582–590); the TROPOMI path needs the
  *full* level-pressure profile per grid cell (or per model level if hybrid).
- Keep `shift_lon`/`order_lon`/`order_lat` handling (line 671+) — it is reused
  so that "pixel → model cell" indexing lines up with the reordered grid.
- Store `model_level_pressures` (or the hybrid coefficients + per-cell
  `surface_pressure`) and a helper to evaluate the model pressure edges at any
  (timestep, cell).

### `get_tropomi_objects` (replaces `get_observational_objects`, line 995)
- For each orbit file: `read_tropomi_orbit(...)`.
- Build the flat arrays: `pix_lat, pix_lon, pix_time, pix_qa, pix_column,
  pix_ak (...,34), pix_amf_total, pix_amf_trop, pix_surf_press,
  pix_tropo_idx, pix_bounds`.
- **Step 1 — quality filter**: keep only `pix_qa ≥ 0.75` *and* finite values. Do
  this first so every later step uses the same valid-pixel set. Also drop pixels
  whose time falls outside the model's valid range.
- Subset to the **model domain** early (point-in-polygon against the grid outline
  built by `create_grid_domain_edge_polygon`, line 817) — most pixels in an orbit
  are outside a regional domain; dropping them before the expensive model read
  mirrors the existing "only read neighbour cells" memory strategy.

### `sample_model_at_pixels` (replaces the role of `n_nearest_neighbour_inverse_distance_weights` + `get_monthly_model_data`, lines 1572 + 1117)
This is the single biggest new piece. Two sub-steps, **step 2.1 (time)** and
**step 2.2 (space)**:

**Spatial — pick each pixel's model cell.** Reuse the ECEF + `cKDTree` pattern
from `n_nearest_neighbour_inverse_distance_weights` (line 1572–1672), but with the
**pixels as query points** and the model grid centres as the tree:
- `interp_spatial_sampling == "centre"` (pixel ≪ cell, the common case): query
  **k=1** → the single model cell containing the pixel centre. Many pixels share
  a cell (correct — each still gets its own kernel later).
- `interp_spatial_sampling == "bilinear"`: query **k=4** and weight the four
  neighbouring cells (or use the model's own grid via xarray `.interpolate` on a
  regular grid).
- `interp_spatial_sampling == "footprint"` (pixel ≳ cell): build each pixel's
  polygon from `latitude_bounds`/`longitude_bounds` and average the model profile
  over the overlapping cells weighted by overlap area
  (`footprint_overlap_weights`).
- Produce, per pixel, a **list of (row, col, weight)** — the analogue of the
  existing `subset_rows`/`subset_cols` memory trick (line 1671–1672). This is
  what lets the model be read only for the cells actually needed.

**Temporal — match each pixel to model time(s).** `closest_or_linear_time`:
- `interp_time_matching == "closest"` → one model timestep index per pixel.
- `interp_time_matching == "linear"` → two bracketing indices + a weight; the
  model profile at the pixel is the linear blend of the two (done per level, so
  the regrid in step 3 stays exact).

**Read the model** at exactly those `(cell, time)` combinations, chunked with
`get_read_chunk_timesteps` (line 1226). For each read slab, for each needed cell
and time, pull the **full vertical profile** (all Z levels), not just `z_index`.
Result: `model_profile[pixel]` = per-level mixing ratio (mol m⁻³ or kg kg⁻¹ —
see units) plus that cell's model level pressures.

### `apply_kernels` (step 3 — **vertical in satellite space**)
Per valid pixel, in this order:
1. **Step 3.1 — vertical regridding.** Build TM5 layer pressures from
   `tm5_level_pressure_edges(pix_ak_anc, tm5_a, tm5_b, pix_surf_press)`. Convert
   the sampled model profile to partial columns
   (`profile_to_partial_columns`), then
   `regrid_profile_conservative(...)` → model partial column on the 34 TM5
   layers. **Conservation check**: the TM5 total must equal the model's
   tropospheric (surface→tropopause) column within tolerance (validation #2).
2. **Step 3.2 — tropospheric kernel.**
   `A_trop = rescale_kernel_to_troposphere(pix_ak, pix_amf_total,
   pix_amf_trop, pix_tropo_idx)`.
3. **Step 3.3 — model-with-kernel column.**
   `model_col[pix] = model_with_kernel_column(partial_cols_tm5, A_trop,
   pix_tropo_idx)` (sum up to and including `pix_tropo_idx`).
4. **Step 3.4 — units.** Bring `model_col` and `pix_column` to the same unit
   (L2 is mol m⁻²; see the conversion factor, §G).
5. **(Optional) AMF-rescale alternative.**
   `amf_col_obs = amf_rescale_observation(pix_column, ...)` — stored as a second
   output if `interp_tropomi_amf_rescale` is set.

This step is **purely per-pixel**; no kernel is ever interpolated or averaged.

### `superob_onto_grid` (step 4 — **horizontal & time in model space**)
- Build the **model time axis** exactly as `get_monthly_model_data` builds
  `yearmonth_time`/`yearmonth_dt` (line ~1130): the output *is* the model's own
  time grid. Map each pixel to its closest model timestep index
  (`closest_or_linear_time`, mode="closest", for the binning — *not* the
  linear-interpolation branch used in step 2).
- Map each pixel to its model cell index (from `sample_model_at_pixels`; the
  footprint case splits a pixel across cells by overlap weight).
- `superob(...)` produces, with **identical** `(time_idx, cell_idx, weight)`
  arrays for both fields:
  - `tropomi_column[t, lat, lon]`
  - `model_with_kernel_column[t, lat, lon]`
  - `n_pixels[t, lat, lon]`
- **Weights**: `interp_tropomi_superob_weights == "equal"` or `"overlap"`.
  **Do not** use inverse-variance (recipe note: it biases low).
- **`n_min`**: mask cells with `n_pixels < interp_tropomi_n_min` in *both* the
  TROPOMI and model-with-kernel fields.
- Cells with no overpass stay **NaN** (recipe: model values must stay masked
  wherever there is no observation).
- **(Optional) uncertainty**: propagate only the random part; keep the systematic
  part at pixel level (recipe step 4). Skip in v1.

### `write_netCDF` (new output schema — replaces line 1674)
- Path: same convention as the existing writer
  (`mod_root/<version>/<prov_mod_code>/<output_res>/<species>/<network>/`),
  file `tropomi_<species>_<yyyymm>.nc`.
- **Dimensions**: `time` (model time axis, in hours/days since month start),
  `latitude`/`longitude` (model grid — 1-D if `crs`, else the 2-D model grid
  centres), plus `layer=34` only if a kernel is stored.
- **Variables**:
  - `time`, `latitude`, `longitude` (model grid, with `coordinates`/
    `grid_mapping` copied from the model file — so downstream
    `read.py` treats it as an ordinary gridded model output).
  - `tropomi_tropospheric_column` (float32) — the observation, on the model grid.
  - `model_with_kernel_column` (float32) — the comparable model field.
  - `tropomi_column_precision` (float32, optional) — propagated random error.
  - `n_pixels` (int32) — pixel count per superob.
  - optional `amf_rescaled_column` (float32).
  - optional `averaging_kernel` (float32, `time×lat×lon×layer`) if you want the
    applied kernel stored for QA (usually skip to save size).
- Same post-processing as the existing writer: `ncks` compress, `chmod 770`/
  `chgrp bsc32` on HPC, optional `/esarchive/recon/prov_interp/` mirror (line
  1674 writer, near its end).
- **Metadata**: `institution`, `creator`, `title` describing "TROPOMI tropospheric
  NO₂ column and model-with-kernel column, superobsed onto the model grid."

### `cleanup` + logging
- Identical to the existing worker: `cleanup()` (line 1989) and
  `create_output_logfile(code, text)` with the 0/1/2 convention the submission
  polls on. No change.

---

## D. Submission changes (`experiment_interpolation_submission.py`)

The orchestrator can keep its whole skeleton (Greasy/SLURM, multiprocessing,
memory estimation, 0/1/2 log polling, shuffling — lines 896–1553). Only the
*discovery* and *memory-estimation* parts need a TROPOMI branch.

1. **Network routing.** The `check_for_ghost` call at line 564 currently decides
   GHOST vs non-GHOST by whether the name contains `/`. Add a third case: a
   TROPOMI network tag (e.g. `tropomi`, or any name in a new
   `settings/interp_satellite_observatories.yaml`) routes into a
   `reading_satellite_swath` branch.

2. **Observation-file discovery (replaces the glob at line 570–593).** For a
   TROPOMI network, do **not** build a `…/<network>/<res>/<species>/` path.
   Instead call `find_tropomi_files(tropomi_root, start, end, processing,
   version)`. `tropomi_root`, `tropomi_processing`, `tropomi_version` come from
   the config (§E). The result is the list of orbit files for the month; the
   "intersecting yearmonths" step (line 789) then intersects the *orbit-file*
   yearmonths with the *model-file* yearmonths. The `file_in_date_range`
   filtering (line 751) needs a TROPOMI-aware variant that reads `t0`/`t1` from
   the filename (via `parse_tropomi_filename`) instead of the `<species>_<date>`
   pattern parsed at line 719–724.

3. **No temporal_resolution_map lookup for the obs side.** The existing code
   walks `temporal_resolution_map[temporal_resolution_to_output]` to pick a model
   *stored* resolution (line 261+). For TROPOMI the "output resolution" is the
   **model's own time axis**, so the job's `temporal_resolution_to_output` should
   be set to the model resolution being read (or a sentinel like
   `tropomi_overpass`). The priority-list logic is simply bypassed for the obs
   side; the model-resolution choice (which stored subdirectory to read) can still
   use the same map.

4. **Memory estimation.** `guess_peak_RSS_per_worker` (line 1312) currently
   estimates from the **model** grid slab (`get_read_chunk_timesteps`). For
   TROPOMI jobs the dominant term is different: the **orbit-file read**
   (`scanline × ground_pixel × layer` averaging kernel is the big variable —
   ~4172×450×34 float32 ≈ 2.5 GB per orbit *if* the full kernel is read at once;
   `read_tropomi_orbit` should read only the subset of pixels inside the model
   domain, and/or stream by scanline). The estimator must be extended to open a
   representative orbit file, read dims/dtype, and bound the per-pixel-slab read
   the same way `get_read_chunk_timesteps` bounds the model read. (Or, simpler:
   cap TROPOMI workers at 1 CPU each and a fixed memory request for v1.)

5. **Argument string & log roots.** The 8-argument command (line 827–838) and the
   `interpolation_log_dir/<prov_mod_code>/<speci>/<network>/<res>/<yearmonth>`
   structure (line 805–864) can stay unchanged — `network` will be the TROPOMI
   tag. The worker's `__main__` dispatch must route a TROPOMI network to
   `TropomiInterpolation` instead of `ModelInterpolation` (see §G routing
   decision).

---

## E. New configuration (settings + management-log variables)

### New config variables (added to the `.conf` / `ProvConfiguration`, and echoed
in the "Variables used for the interpolation" block so the worker recovers them
from the management log exactly like the existing 12, line 156–177):

| Key | Default | Meaning |
|---|---|---|
| `tropomi_root` | `/esarchive/obs/sentinel/tropomi/original_files/NO2` | Root of the L2 tree. |
| `tropomi_processing` | `OFFL` | `OFFL` / `NRT` / `RPRO` subdir. |
| `tropomi_version` | `None` (→ newest `v*`) | Pin a processor version, e.g. `v020901`. |
| `interp_tropomi_qa_threshold` | `0.75` | Step 1: keep pixels with `qa_value ≥ this`. |
| `interp_tropomi_time_matching` | `closest` | `closest` \| `linear` (step 2.1). |
| `interp_tropomi_spatial_sampling` | `centre` | `centre` \| `bilinear` \| `footprint` (step 2.2). |
| `interp_tropomi_superob_weights` | `equal` | `equal` \| `overlap` (step 4). |
| `interp_tropomi_n_min` | `1` | Mask superobs with fewer pixels (step 4). |
| `interp_tropomi_amf_rescale` | `false` | Also write the AMF-rescaled observation (step 3 alt). |
| `interp_tropomi_store_kernel` | `false` | Also store the applied averaging kernel (QA only). |
| `interp_tropomi_units` | `mol_m2` | Common output unit (see §G units). |

### New/extended settings files
- **`settings/interp_satellite_observatories.yaml`** (new): maps a network tag to
  `{species: {root, default_version, pixel_size_km, ...}}`, e.g.
  `tropomi: {no2: {root: …, version: null}}`. Lets `get_all_networks`
  (submission line 1699) list TROPOMI as a valid network and gives the worker a
  single place to look up observatory-specific constants.
- **`settings/interp_models.yaml`**: already lists model types and their 3-D
  paths. **Add a `vertical` hint per model** naming the NO₂ 3-D variable and its
  level-pressure variables (or hybrid `a`/`b`/`psfc`), so
  `get_model_information` knows what to read. (MONARCH / NMMB-CTM /
  wrf-hermes-cmaq / CAMS each store NO₂ differently — this hint is essential.)
- **`settings/species.yaml`** (or the GHOST standards): register a
  `tropospheric_no2` species entry with `extreme_lower_limit`/`extreme_upper_limit`
  so the existing out-of-range→NaN logic (worker step 7, "sets values outside the
  GHOST extreme limits to NaN") still applies to the model-with-kernel column.

## F. Output schema & downstream (`read.py`)

The output netCDF is deliberately shaped **like a normal gridded model output**
(1-D `latitude`/`longitude` for a `crs` grid, `grid_mapping`, `time` in
"hours/days since month start") so that `providentia/read.py` can ingest it with
no changes and the existing statistics/plotting pipeline can treat
`model_with_kernel_column` as a "model" and `tropomi_tropospheric_column` as the
"observation". The only new convention is that **the field is NaN outside
overpass hours** — downstream statistics must respect the mask (which they
already do for missing station data). This is the key to "fit Providentia's
existing workflow" from the recipe's Approach section.

- **Comparison variables** (the pair to feed a model-vs-obs diagnostic):
  `tropomi_tropospheric_column` (obs) vs `model_with_kernel_column` (model).
- **Auxiliary**: `n_pixels` (useful for weighting / confidence), optional
  `tropomi_column_precision`, optional `amf_rescaled_column`.
- **What is NOT written**: any interpolated/averaged kernel (the recipe forbids
  it), and no per-pixel data (everything is already superobsed to the model
  grid). If a pixel-level QA plot is wanted, generate it from the raw orbit
  files separately, not from this product.

---

## G. Risks, open decisions & the units note

### Units note (step 3.4 — get this right or everything is off by 10¹⁹)
- L2 `nitrogendioxide_tropospheric_column` is **mol m⁻²**
  (`standard_name = troposphere_mole_content_of_nitrogen_dioxide`).
- Model NO₂ is usually **kg kg⁻¹** (mixing ratio) or a vertical concentration.
  To get a partial column in mol m⁻² per level:
  `partial_column_l = mixing_ratio_l · (p_l,upper − p_l,lower) / (g · M_air)`
  → mol m⁻² (M_air ≈ 0.029 kg mol⁻¹, g ≈ 9.81). The model **must** be expressed
  relative to its *own* level pressures so the regrid is exact.
- If `interp_tropomi_units == "molec_cm2"`, multiply the final columns by
  `6.022×10¹⁹` (the file's
  `multiplication_factor_to_convert_to_molecules_percm2` attribute) — both the
  TROPOMI and model-with-kernel columns, by the same factor.
- The model `extreme_lower/upper_limit` in `species.yaml` must be expressed in
  the *same* unit used for the output, or the out-of-range→NaN step misfires.

### Decisions to settle before coding (mirrors the recipe's "Open questions",
plus code-side ones)
1. **Routing**: how does a TROPOMI job reach `TropomiInterpolation`? Options —
   (a) a new `network_type: satellite` in the config, (b) a name-prefix
   convention (`tropomi/…`), (c) a new entry in
   `settings/interp_satellite_observatories.yaml` that `get_all_networks`
   surfaces. I'd pick (c): it keeps the network list data-driven.
2. **Default time-matching** (closest vs linear) and whether it should depend on
   the model output frequency (recipe: linear recommended for 3-hourly).
3. **Default superob weighting** (equal vs overlap) and the default `n_min` per
   averaging period.
4. **Target grid when pixels ≥ cells** — pixel space or a coarser common grid
   (recipe step 4's "when pixels are larger" caveat). v1: emit a warning and
   write the pixel-space comparison; do **not** silently regrid a coarse swath
   onto a fine model grid.
5. **Memory strategy for the averaging kernel** — read only in-domain pixels /
   stream by scanline (recommended), or read the whole orbit (simplest, ~2.5 GB
   per orbit).
6. **AMF-rescale alternative**: always compute it (cheap) or only on request
   (`interp_tropomi_amf_rescale`).

### Risk register
- **Vertical regrid conservation** is the highest-risk numeric step. A non-
  conservative regrid silently changes the column and biases the comparison.
  Unit-test `regrid_profile_conservative` against (a) identity TM5 = model grid
  and (b) a uniform profile.
- **Hybrid-coordinate surface-pressure mismatch**: TROPOMI uses its own
  `surface_pressure`; the model uses its terrain/`psfc`. If they disagree, the
  lowest TM5 layer will not align with the model surface. The recipe flags this
  (step 3.1 "handle any difference … e.g. from terrain"). Decide a policy
  (use the model's `psfc` for the regrid and treat the TROPOMI `surface_pressure`
  only as a sanity check, or vice-versa).
- **Tropopause index**: `tm5_tropopause_layer_index` is an integer index; confirm
  it is 0- or 1-based and consistent with the `layer` dim ordering (the file says
  `positive = "down"`, so index 0 = top). Off-by-one here moves the whole
  tropospheric sum.
- **`layer` dim ordering vs model level ordering**: TM5 layers are top-down
  (`positive = "down"`); model levels are usually bottom-up or top-down depending
  on `positive`. The regrid must align them explicitly (the existing
  `interp_reverse_vertical_orientation` flag is the model-side analogue).
- **Clouds / retrieval quality**: `qa_value ≥ 0.75` is the PUM threshold, but the
  recipe notes systematic error (AMF, prior, clouds) is shared by neighbours — so
  superobbing does *not* reduce it. Do not let downstream statistics treat the
  propagated `n_pixels` as reducing that systematic part.
- **Multi-orbit coverage**: a regional domain may see 1–3 overpasses/day; some
  model timesteps may have **zero** pixels (NaN). That is correct and must be
  preserved; do not forward-fill (recipe: "comparing overpass observations with
  daily-mean model values is not valid for NO₂").


## H. Mapping the recipe's Validation list to tests
Each validation check in the recipe becomes a unit/integration test:

| Recipe validation | Where it lives |
|---|---|
| Identity kernel → model column = raw model tropospheric column | `apply_kernels` test: set `ak=1` on the tropo layers, `M=M_trop`. |
| Vertical regridding conserves total column | `regrid_profile_conservative` test (uniform + linear profiles). |
| Footprint weights sum to 1 | `footprint_overlap_weights` test. |
| Uniform model field → same result under every sampling method | `sample_model_at_pixels` test: `centre` vs `bilinear` vs `footprint` agree. |
| Time-constant model → closest == linear | `closest_or_linear_time` + regrid test. |
| Superobbing a uniform field returns that value | `superob` test (equal & overlap weights). |
| Kernel approach == AMF rescaling (same model:obs ratio) | `apply_kernels` + `amf_rescale_observation` test. |
| Visual check on one orbit | Integration: run one orbit file end-to-end, plot TROPOMI vs model-with-kernel. |

## I. Suggested build order (phases)
1. **Phase 0 — read layer**: `parse_tropomi_filename`, `find_tropomi_files`,
   `read_tropomi_orbit` + unit tests against the known-good
   `v020901/…42023…nc` file. No model involved.
2. **Phase 1 — vertical machinery** (the hard part): `tm5_level_pressure_edges`,
   `profile_to_partial_columns`, `regrid_profile_conservative`,
   `rescale_kernel_to_troposphere`, `model_with_kernel_column`,
   `amf_rescale_observation` + the full unit-test suite from §H. Validate on a
   single pixel against a hand-computed column.
3. **Phase 2 — worker, "centre + closest" minimal path**: `TropomiInterpolation`
   with `centre` spatial sampling and `closest` time matching, `equal`
   superob weights. End-to-end on one orbit + one model month; visual QA.
4. **Phase 3 — submission integration**: routing (§D.1), discovery (§D.2),
   memory estimation (§D.4), and `__main__` dispatch to the new class.
5. **Phase 4 — options**: `bilinear`/`footprint` sampling, `linear` time
   matching, `overlap` superob weights, `n_min` masking, AMF-rescale output,
   uncertainty propagation.
6. **Phase 5 — downstream**: confirm `read.py` ingests the new product, wire the
   `tropomi_tropospheric_column` vs `model_with_kernel_column` pair into the
   existing statistics/plots.

