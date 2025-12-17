# Analysis scripts

## Optional: create a Python environment
A requirements.txt file is provided with the dependencies for running the
scripts. One way to use it is to create a fresh environment as follows:

```bash
python -m venv venv
source venv/bin/activate        # Linux/macOS
# or:
# venv\Scripts\activate         # Windows PowerShell
```
and install the dependencies as
```bash
pip install -r requirements.txt
```

## The contents of the scripts
The scripts can be split into two categories.

1. Those that start with `compute_`, demonstrate how to compute various turbulent
   statistics from probe data. This requires probe data stored as
   `probes_u.hdf5` to be present in the cases M1, M2 and M3. Due to its size
   these files are not present in the archive, see the top level README.md for
   obtaining reduced data for the M1 case. For converting OpenFOAM ASCII probe
   output to hdf5, see the `convert_probes_to_hdf5.py` script.

   - `compute_plane_statistics.py`. Computes velocity statistics using probe
     data in hdf5 format for cases M1, M2, M3.    - `compute_spanwise_spectra.py`. Computes the spanwize spectra. Requires
     the probe data in hdf5 format.
   - `compute_spectral_coherence.py`. Computes spectral coherence.
   - `compute_two_point_corrs.py`. Demonstrate 3 ways of computing two-point
     correlations, leading to equivalent results.

2. Those that start with `post_`, post-process results and produce figures. In
   addition, some will print the errors in utau, that are reported in the Tables
   in the paper.
  - `post_main.py`. Produces Figures 2, 3, 4, 5, 6, 9, 10, 12, 13, 14. This is
    the main post-processing script for the main simulation cases M1, M2, and
    M3.
  - `post_skewness_and_flattness.py`. Produces Figures 7 and 8, but without the
    DNS data, because it is not publicly available. Shows skewness and flatness
    profiles.
  - `post_pimple_vs_rksym.py`. Produces Figures 15 and 16. Compares pimpleFoam
    with rkSymFoam
  - `post_implicit_vs_sigma.py`. Produces Figures 17 and 18. Compares implicit
    LES and Sigma LES.
  - `post_plane_vs_volume_statistics.py`. Produces Figure 19. Compares
    volume-averaged and plane-averaged statistics.
  - `plot_re180.py`. Produces Figures 21 and 22. Pertains to simulations at
    Re_tau 180.
  - `post_linear_vs_lust.py`. Produces Figures 23 and 24. Compares linear and
    LUST schemes.


