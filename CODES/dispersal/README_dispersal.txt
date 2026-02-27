Temperature-dependent predator–prey dynamics with adaptation and dispersal under climate warming: Code for Manuscript (Supplementary Material for Review)

OVERVIEW
This archive contains MATLAB scripts to reproduce the analyses and figures used in the manuscript:
- time series of prey/predator densities and traits across patches,
- parameter grid scans over thermal optima (Topt_x, Topt_y),
- patch-wise mean densities and extinction risk (PoE),
- dispersal/initial-temperature 3D contour plots,
- a simple Poincaré-section diagnostic related to chaotic dynamics.

CONTENTS
- time_series.m
  Plot prey/predator densities and trait values over time for a 15-patch system.

- scan_Topt_grid.m
  Scan a grid of (Topt_x, Topt_y) values and simulate the model for each pair.
  Saves results to R.mat as a 29 x 29 cell array where each cell stores a
  1 x 15 vector of scenario codes (0–3) for the 15 patches.

- model_rhs.m
  Right-hand side (RHS) of the ODE system used by all scripts (called via ode45).

- main_density_extinction.m
  Compute mean densities per patch and an index of extinction risk. Produces
  summary plots versus initial mean habitat temperature.

- dispersal_graph.m
  Visualize slices of R.mat as 3D contour surfaces across bands of initial temperature
  (LE: 12–15, TC: 16–20, TE: 21–26).

- chaos.m
  Build a simple Poincaré section from the time series (default: patch 1) by
  recording crossings of fixed lines (P = 2, D = 3). Also plots the corresponding
  prey/predator time series. Thresholds can be adjusted inside the script.

- R.mat
  Output produced by scan_Topt_grid.m (included here for convenience).

REQUIREMENTS
- MATLAB (base installation; uses ode45/odeset). No toolboxes required.
- All scripts assume they are executed from the folder containing these files.

HOW TO RUN
1) (Optional) Run scan_Topt_grid.m to regenerate R.mat.
   If you only need the figures that depend on R.mat, the included file suffices.
2) Run time_series.m to reproduce the time-series figures.
3) Run main_density_extinction.m for mean densities and extinction-risk plots.
4) Run dispersal_graph.m to generate 3D contour plots from R.mat.
5) Run chaos.m to produce the Poincaré section and companion time series.

NOTES
- Numerical tolerances are set within each script (odeset). Results may vary slightly
  with MATLAB versions due to solver details.
- For long integrations or stiff regimes, consider relaxing tolerances or decreasing
  step sizes as appropriate.
- Figures are shown in MATLAB’s figure window. If you prefer files, add saveas() or exportgraphics().

ANONYMITY
This package contains no author names or affiliations in filenames or comments.
Please use the journal submission system for any correspondence during peer review.

CONTACT
All communication should occur exclusively through the journal’s submission system.
