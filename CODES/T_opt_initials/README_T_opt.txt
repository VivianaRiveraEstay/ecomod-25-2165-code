# Thermal-optima (Topt_x, Topt_y) scans with adaptation scenarios — Code for Manuscript (Supplementary Material for Review)

OVERVIEW
This archive contains MATLAB code to reproduce parameter-space partitions over the thermal optima of prey and predator (T_{opt,x} and T_{opt,y}), under climate warming. The scans can be repeated while varying:
- Shape parameters of thermal functions birth-rate breadth \theta for prey; attack-rate breadth \sigma for predator.
- Initial habitat temperature T(0),
- Adaptation mode: no adaptation, prey-only adaptation, or both species adapt.

Each grid point is classified into one of four outcomes (codes 0–3): extinction, prey-only persistence, coexistence at steady state, or coexistence with oscillations.

CONTENTS

model.m
Right-hand side of the ODE system used throughout. Encodes temperature-dependent birth/death/attack/handling and optional adaptive trait dynamics. Called by the scan script via `ode45`.

T_opt_initials.m  
Main driver that scans a grid of T_{opt,x} and T_{opt,y}, integrates the model for each pair, and assigns a scenario code based on end-of-run diagnostics (mean/amp thresholds). Edit parameter ranges at the top (e.g., Topt_x_0, Topt_y_0, \theta, \sigma, \epsilon, etc.) and choose adaptation mode by setting evolution speeds (Gx, Gy) to 0 (off) or >0 (on). Produces a matrix of codes in memory and (optionally) saves to .mat (see comments in the script).

- Efect_amax_Sa_Appendix 
  Plotting utilities for appendix-style figures exploring how the partition changes with a_max (maximum attack rate) and sigma (attack breadth). Scripts typically load precomputed result files (e.g., R1_*.mat, R2_*.mat) and render 2D/3D contour visualizations.

- example graficas_diferentes_bmax  
Minimal examples illustrating how the partition varies with prey maximum birth rate `b_max`. Useful for sanity-checking color maps, axes, and overlays.

REQUIREMENTS
- MATLAB (base install; tested with ode45/ odeset). No toolboxes required.
- Run scripts from the folder where the files reside (or add the folder to the MATLAB path).

HOW TO RUN
1. Set parameter ranges** in T_opt_initials.m:  
   adjust Topt_x_0, Topt_y_0, the initial habitat temperature x5 (or T(0)), and any shape parameters (theta, sigma).

2. Choose adaptation mode (inside T_opt_initials.m):  
   - No adaptation: set Gx = 0; Gy = 0; 
   - Prey-only adaptation: set Gx > 0; Gy = 0;  
   - Both adapt: set Gx > 0; Gy > 0;

3. Run the scan: execute T_opt_initials.m.  
   The script integrates the system on the specified grid and returns a matrix (or cell) of scenario codes (0–3). You can save it using save('R.mat','R') or the filenames referenced in the plotting scripts.

4. Make figures: open the plotting scripts in Efect_amax_Sa_Appendix/ (and/or in example graficas_diferentes_bmax/) and run them. These expect .mat files with the same grid shape you configured in step 1.

NOTES
- Solver tolerances are set in each script via odeset. For long runs or stiff settings, consider relaxing tolerances or shrinking the scanning grid for quicker turnaround.
- Color maps are discrete (four classes); ensure your contourf call uses fixed levels [0 1 2 3] when visualizing outcome codes.
- To export figures instead of showing them interactively, add exportgraphics saveas calls where indicated in comments.

ANONYMITY
This package contains no author-identifying information in filenames or comments. Use the journal system for any correspondence during peer review.

CONTACT
All communication should occur exclusively through the journal’s submission system.