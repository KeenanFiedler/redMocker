# redMocker

A C implementation of a Halo Occupation Distribution (HOD) model for populating N-body dark matter halo catalogs with synthetic galaxies. The code assigns central and satellite galaxies to host halos, draws luminosities, and assigns photometric colors calibrated against redMaPPer calibrations on Dark Energy Survey data.

---

## Table of Contents

- [Overview](#overview)
- [Dependencies](#dependencies)
- [Building](#building)
- [Usage](#usage)
- [Parameters](#parameters)
- [Output Format](#output-format)
- [File Structure](#file-structure)
- [Data Structures](#data-structures)

---

## Overview

`compute_mocks` reads a dark matter halo catalog in HDF5 format, applies an HOD prescription to populate each halo with a central and satellite galaxies, assigns redshift-dependent luminosities and multi-band photometric colors, and writes the resulting galaxy catalog to an HDF5 output file.

Key features:
- Redshift-evolving Schechter luminosity function with a bright/faint split
- NFW radial profile sampling for satellite positions (Correa et al. 2015 concentration–mass relation)
- Multivariate Gaussian color model calibrated to redMaPPer photometry (g, r, i, z bands)

---

## Dependencies

| Library | Minimum Version | Purpose |
|---------|-----------------|---------|
| [HDF5](https://www.hdfgroup.org/solutions/hdf5/) | 1.10 | Halo catalog I/O |
| [GSL](https://www.gnu.org/software/gsl/) | 2.0 | RNG, special functions, linear algebra |
| A C99-compatible compiler | — | `cc` / `gcc` / `clang` |

The simplest way to satisfy these dependencies is via a Conda environment:

```bash
conda install -c conda-forge hdf5 gsl
```

---

## Building

The build system uses the active Conda environment's prefix to locate HDF5 and GSL headers and libraries. Activate your environment first, then:

```bash
make all
```

This produces the `compute_mocks` executable. To clean build artifacts:

```bash
make clean
```

---

## Usage

```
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

## Parameters

| Position | Name | Description |
|----------|------|-------------|
| 1 | `L_amp` | Overall amplitude of the central luminosity–mass relation |
| 2 | `sigma_L` | Log-normal scatter in central luminosity (dex) |
| 3 | `logM0` | Log₁₀ of the satellite cutoff mass M₀ (M☉/h) |
| 4 | `logM1` | Log₁₀ of the satellite normalization mass M₁ (M☉/h) |
| 5 | `alpha` | Power-law slope of the mean satellite occupation |
| 6 | `A_con` | Rescaling factor for the NFW concentration |
| 7 | `seed` | Integer seed for the GSL RNG (for reproducibility) |
| 8 | `corr_coeff` | Off-diagonal correlation coefficient for the color covariance matrix |
| 9 | `sigintsq` | Intrinsic variance in log satellite count |
| 10 | `beta_L` | Linear redshift evolution coefficient for `L_amp` |
| 11 | `gamma_L` | Quadratic redshift evolution coefficient for `L_amp` |
| 12 | `beta_M` | Power-law redshift evolution index for `logM1` |
| 13 | `beta_alpha` | Linear redshift evolution coefficient for `alpha` |
| 14 | `halo catalog` | Path to the input HDF5 halo catalog (`/halos` dataset) |
| 15 | `galaxy mock` | Path for the output HDF5 galaxy catalog |
| 16 | `halo environment` | Path to the HDF5 halo environment file (density percentiles) |

---

## Output Format

The output HDF5 file contains a single compound dataset named `particles` with one entry per galaxy. Each entry has the following fields:

| Field | Type | Description |
|-------|------|-------------|
| `x`, `y`, `z` | `double` | Comoving coordinates (Mpc/h) |
| `m_z` | `double` | Magnitude in z-band |
| `m_i` | `double` | Magnitude in i-band |
| `m_r` | `double` | Magnitude in r-band |
| `m_g` | `double` | Magnitude in g-band |
| `sim_chisq` | `double` | Color chi-squared relative to redMaPPer red sequence (3 dof) |
| `redshift` | `double` | Galaxy redshift (inherited from host halo) |
| `haloid` | `int` | Index of the host halo in the input catalog |
| `host_mass` | `double` | Virial mass of the host halo (M☉/h) |
| `cen_flag` | `int` | 1 = central galaxy, 0 = satellite |
| `id` | `int` | Unique galaxy index in the output catalog |

---

## File Structure

```
.
├── Makefile            # Build rules; requires active Conda env with HDF5 + GSL
├── read_hdf5.h         # Shared header: struct definitions and function prototypes
├── read_hdf5.c         # HDF5 readers for halo catalog and environment data
├── write_hdf5.c        # HDF5 writer for the output galaxy catalog
├── hod.c               # Core HOD logic: Schechter sampling, color assignment,
│                       #   satellite finding, NFW placement, populate_hod()
├── NFW_CDF.c           # NFW cumulative distribution function sampler
└── compute_mocks.c     # Main entry point: argument parsing, timing, top-level call
```

---

## Data Structures

Defined in `read_hdf5.h`:

**`hostDMH`** — Input dark matter halo
```c
typedef struct halo {
    double mass;          // Virial mass (M☉/h)
    double X, Y, Z;       // Comoving position (Mpc/h)
    double R;             // Virial radius r98 (Mpc/h)
    double redshift;      // Halo redshift
    double env_percentile;// Local density percentile (0–1)
} hostDMH;
```

**`galaxy`** — Output galaxy
```c
typedef struct HODgal {
    double X, Y, Z;       // Position (Mpc/h)
    double M_Z, M_I, M_R, M_G; // Absolute magnitudes
    double sim_chisq;     // Red-sequence chi-squared
    double redshift;
    int    haloid;        // Host halo index
    double host_mass;     // Host halo mass
    int    cen_flag;      // 1=central, 0=satellite
    int    id;            // Global galaxy index
} galaxy;
```

**`halo_metadata`** — Input environment data
```c
typedef struct _halo_metadata {
    double mass;          // Halo mass (M☉/h)
    double density;       // Local matter density
    double percentile;    // Density rank percentile
} halo_metadata;
```

---

## References

- Zehavi et al. (2011) — HOD satellite occupation prescription  
- Correa et al. (2015) — NFW concentration–mass–redshift relation  
- Rykoff et al. (2014) — redMaPPer photometric color calibration