# redMocker

A C implementation of a Halo Occupation Distribution (HOD) model for populating N-body dark matter halo catalogs with synthetic galaxies, integrated with a complete Python post-processing, calibration, and spatial analysis pipeline. The core C engine assigns central and satellite galaxies to host halos, draws luminosities, and assigns photometric colors calibrated against redMaPPer calibrations on Dark Energy Survey (DES) data. The downstream Python pipeline handles coordinate conversions, photometric error modeling, redMaPPer cluster finder orchestration, photo-z computation, selection cuts, and angular correlation statistics.

---

## Table of Contents

- [Overview](#overview)
- [Dependencies](#dependencies)
- [Building](#building)
- [Core HOD Engine Usage](#core-hod-engine-usage)
- [Core HOD Parameters](#core-hod-parameters)
- [Core HOD Data Structures](#core-hod-data-structures)
- [Python Post-Processing & Clustering Pipeline](#python-post-processing--clustering-pipeline)
  - [Pipeline Workflow Overview](#pipeline-workflow-overview)
  - [Detailed Script Reference](#detailed-script-reference)
  - [Configuration Management](#configuration-management)

---

## Overview

`compute_mocks` reads a dark matter halo catalog in HDF5 format, applies an HOD prescription to populate each halo with a central and satellite galaxies, assigns redshift-dependent luminosities and multi-band photometric colors, and writes the resulting galaxy catalog to an HDF5 output file.

Key engine features:
- Redshift-evolving Schechter luminosity function with a bright/faint split.
- NFW radial profile sampling for satellite positions (Correa et al. 2015 concentration–mass relation).
- Multivariate Gaussian color model calibrated to redMaPPer photometry ($g, r, i, z$ bands).

The accompanying Python suite transforms these raw spatial mocks into a synthetic survey realization matching deep-field photometric depths, computes red-sequence redshfits, and validates clustering signatures.

---

## Dependencies

### Core C Engine
| Library | Minimum Version | Purpose |
|---------|-----------------|---------|
| [HDF5](https://www.hdfgroup.org/solutions/hdf5/) | 1.10 | Halo catalog I/O |
| [GSL](https://www.gnu.org/software/gsl/) | 2.0 | RNG, special functions, linear algebra |
| A C99-compatible compiler | — | `cc` / `gcc` / `clang` |

### Python Post-Processing Pipeline
- **Numerical & Spatial Data Analysis:** `numpy`, `scipy`, `h5py`, `astropy`, `matplotlib`
- **Healpix Spatial Geometry:** `healpy`, `healsparse`
- **Cluster Finder & Photometry:** `redmapper`
- **Spatial Statistics & Clustering:** `Corrfunc`

The simplest way to satisfy these dependencies is via a Conda environment:

```bash
conda install -c conda-forge hdf5 gsl numpy scipy h5py astropy healpy healsparse matplotlib
pip install corrfunc redmapper

```

---

## Building

The build system uses the active Conda environment's prefix to locate HDF5 and GSL headers and libraries. Activate your environment first, then run:

```bash
make all

```

This produces the `compute_mocks` executable. To clean build artifacts:

```bash
make clean

```

---

## Core HOD Engine Usage

```bash
./compute_mocks L_amp sigma_L logM0 logM1 alpha A_con seed corr_coeff \
                sigintsq beta_L gamma_L beta_M beta_alpha \
                <halo_catalog.hdf5> <output_mocks.hdf5> <halo_environment.hdf5>

```

### Example

```bash
./compute_mocks 1.0 0.15 11.5 12.5 1.0 1.0 42 0.5 0.1 0.0 0.0 0.0 0.0 \
    halos.hdf5 galaxies.hdf5 environment.hdf5

```

---

## Core HOD Parameters

| Position | Name | Description |
| --- | --- | --- |
| 1 | `L_amp` | Overall amplitude of the central luminosity–mass relation |
| 2 | `sigma_L` | Scatter in the log-luminosity of central galaxies |
| 3 | `logM0` | Threshold mass parameter for satellite occupation |
| 4 | `logM1` | Characteristic mass scale for satellite occupation |
| 5 | `alpha` | Power-law index for satellite occupation scale |
| 6 | `A_con` | Normalization factor for the concentration-mass relation |
| 7 | `seed` | Random number generator seed |
| 8 | `corr_coeff` | Correlation coefficient linking physical parameters |
| 9 | `sigintsq` | Intrinsic color variance/scatter squared |
| 10 | `beta_L` | Redshift scaling parameter for central luminosity |
| 11 | `gamma_L` | Second-order redshift scaling parameter for central luminosity |
| 12 | `beta_M` | Redshift evolution parameter for halo mass scaling |
| 13 | `beta_alpha` | Redshift evolution parameter for satellite power-law index |

---

## Core HOD Data Structures

Defined in `read_hdf5.h`:

**`hostDMH`** — Input dark matter halo

```c
typedef struct halo {
    double mass;           // Virial mass (M☉/h)
    double X, Y, Z;        // Comoving position (Mpc/h)
    double R;              // Virial radius r98 (Mpc/h)
    double redshift;       // Halo redshift
    double env_percentile; // Local density percentile (0–1)
} hostDMH;

```

**`galaxy`** — Output galaxy

```c
typedef struct HODgal {
    double X, Y, Z;             // Position (Mpc/h)
    double M_Z, M_I, M_R, M_G;  // Absolute magnitudes
    double sim_chisq;           // Red-sequence chi-squared
    double redshift;
    int    haloid;              // Host halo index
    double host_mass;           // Host halo mass
    int    cen_flag;            // 1=central, 0=satellite
    int    id;                  // Global galaxy index
} galaxy;

```

---

## Python Post-Processing & Clustering Pipeline

The Python sub-directory transforms raw comoving comoving mock simulations into realistic synthetic catalogs matching the geometric footprint, photometric depths, and color dependencies of the Dark Energy Survey (DES).

### Pipeline Workflow Overview

```
 [1. hostDMH Halos] ──> (compute_mocks Engine) ──> [2. Raw HOD Gals]
                                                            │
 [4. Custom redMaPPer Cat] <── (afterburners.py) <──────────┘ (Inject RA/DEC & Depth Errors)
         │
         ├──> (find_photoz.py) ──> [5. Multi-proc Photo-Z Estimates]
         │                                   │
         └──> (cut.py) <─────────────────────┘ (Apply 0.2 L* Absolute Thresholds)
                 │
                 └──> (get_ra_dec.py) ──> [6. Target Arrays (.npz)]
                                                   │
                                           (compute_counts.py) ──> [7. Angular 2PCF w(θ)]

```

### Detailed Script Reference

#### 1. `final_run.py`

The top-level execution manager. It automates entire multi-step batches utilizing `ProcessPoolExecutor` for concurrency. It:

* Orchestrates inputs to `/spiffball/kfiedler/LCcHOD/compute_mocks`.
* Dynamically patches calibration configuration templates (`run_default.yml` to `run.yml`) to embed limiting band fields (`g, r, i`), `healsparse` depth maps (`depth_map_full_i.hs`), and processing constraints.
* Triggers downstream steps sequentially.

#### 2. `afterburners.py`

Applies simulated observer dynamics onto comoving properties:

* Shifts comoving cartesian positions ($X, Y, Z$) to avoid origin singularities and uses `healpy.vec2ang` to resolve them into real Equatorial coordinates (`ra`, `dec`).
* Converts absolute physical colors to true/observed magnitudes based on a simulated survey zero-point (`m_zp = 30`).
* Infuses realistic, depth-dependent flux error properties by running mock detections through a localized Poissonian model tracking specified $5\sigma$ depth thresholds ($m_{\text{lim}}$).

#### 3. `create_redmapper.py` / `create_gal_cat.py`

Reformats general HDF5 galaxy datasets into custom structured NumPy arrays natively expected by the redMaPPer cluster-finding ecosystem. It structure-maps identifiers, appends extinction fields (`ebv = 0`), and loads metadata properties like survey footprint area (`AREA = 5158` sq deg) and reference indices (`REF_IND = 3` for $z$-band).

#### 4. `find_photoz.py`

Computes red-sequence photometric redshifts for every synthetic entity. It coordinates a parallelized worker pool (`multiprocessing.Pool`) to process separate catalog components, loading redMaPPer configurations (`des_cal_iter3_pars.fit`) and running `redmapper.ZredColor.compute_zreds` to derive point estimates (`zred`, `zred2`) and corresponding uncertainties.

#### 5. `cut.py`

Performs volume completeness and brightness selection cuts. It evaluates each object against absolute tracking lookup frames ($0.2 L^*$ threshold functions across standard cosmological redshift bounds), purging low-luminosity outliers that fall below detectable completeness lines.

#### 6. `get_ra_dec.py`

An optimization utility that reads post-selection HDF5 arrays, isolates spatial positions (`ra`, `dec`), pulls down corrected red-sequence estimates (`zred2`), and exports them into tiny, compressed archive files (`_ra_dec.npz`) to facilitate rapid downstream grouping analysis.

#### 7. `compute_counts.py`

The statistical verification script. It loads real coordinate arrays alongside pre-computed survey random fields (`randoms_5000.npz`), sections target populations into explicit redshift shells (e.g., $0.2 < z < 0.35$, $0.35 < z < 0.5$, $0.5 < z < 0.65$), and runs `Corrfunc.mocks.DDtheta_mocks` to measure mock-to-mock pair distributions ($DD$) and mock-to-random distributions ($DR$). This yields spatial angular correlation profiles $w(\theta)$ used to audit synthetic galaxy clustering against observational standards.

### Configuration Management

When building a full end-to-end iteration, configuration states are verified automatically by `edit_run_yml(run_index)` in `final_run.py`. This step modifies the raw auto-generated output configuration structures (`run_default.yml`) into production configurations (`run.yml`):

```python
REPLACEMENTS = [
    ("vlim_bands: []", "vlim_bands:\n- i\n- r\n- g"),
    ("vlim_depthfiles: []", "vlim_depthfiles: \n- .../depth_map_full_i.hs\n..."),
    ("calib_run_min_nside: 1", "calib_run_min_nside: 32")
]
```