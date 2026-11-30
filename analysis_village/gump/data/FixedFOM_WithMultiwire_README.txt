FixedFOM_WithMultiwire  (v3, 2026-11-25, J. Zennamo)
====================================================

Per-spill friend files for ../FixedFOM_WithImprovements/: same spills, same row order, tree "bnbinfo".

  sbnd_run1_part1_mwfom.root   <->  sbnd_run1_part1_fixed_fx.root   (18,275,106 spills)
  sbnd_run1_part2_mwfom.root   <->  sbnd_run1_part2_fixed_fx.root   (33,196,628)
  sbnd_run1_dev_mwfom.root     <->  sbnd_run1_dev_fixed_fx.root     (950,943)
  icarus_run4_full_mwfom.root  <->  icarus_run4_full_fixed_fx.root  (79,642,543)

Row i is the same spill in both files.  run, subrun, event and t (= spill_time_sec * 1e9 + spill_time_nsec) are
included so you can also join on them.  ROOT:  fx->AddFriend("mw = bnbinfo", "sbnd_run1_part2_mwfom.root");

HOW TO USE
 1. Keep your beam-quality selection from the FixedFOM files (toroid, horn current, ...).
 2. Cut on  FOM_mw_or_best > 0.98  instead of FOM_best > 0.98.
    FOM_mw_or_best = multiwire FOM where a line could be fitted (95-97% of beam spills), FOM_best otherwise.
 3. Effective POT = sum over the spills that pass of  tor_used * w_effpot.
    w_effpot = interaction-probability yield relative to a centered beam (what the flux MC assumes).
    SBND Run 1 mean -0.50% (part 1 -0.08%, Apr 10-May -0.48%, June -0.97%, July 1-8 -1.46%).
    Systematic on the yield: +-0.2% part 1, +0.5/-1.1% part 2, ~+-0.8% Run 1 (anchor +-0.5 mm).
    The yield is a 1 - exp(-L/lambda_I) proxy, not yet checked with G4BNB; it scales the rate, not the shape.
    Without w_effpot, rates per POT are ~0.5% low on average and drift down with time (up to ~1.5% in July).

BRANCHES
  FOM_best          old FOM (for comparison)
  FOM_mw            multiwire FOM, NaN when no line
  FOM_mw_or_best    FOM_mw, falling back to FOM_best           <- cut on this
  mw_status         0: 3 devices in both planes, 1: a 2-device fit, 2: no line (fallback)
  w_effpot          effective-POT weight, Y_mw_or_best / Y_c    <- weight POT with this
  Y_mw, Y_best, Y_c, Y_mw_or_best   yields from the multiwire / FOM_best / centered beam
  hpos_mw, hang_mw, vpos_mw, vang_mw   multiwire-line position (mm) and angle (mrad) at the target
  chi2_x, chi2_y, ndev_x, ndev_y, err_x, err_y, outl_x, outl_y, fside_mw   line-fit diagnostics
  clip_x, clip_y    M875/M876 fit window ran off the last wire (bit 0 M875, bit 1 M876); M875 x corrected
  M875_x, M875_y, M876_x, M876_y, HPTG1, VPTG2   device readings used in the lines (mm)

METHOD
  Straight-line fits per spill through M875, M876 and HPTG1 (x) / VPTG2 (y), anchored to SBND Run 1 week 1
  (Feb 13-20 2025), with outlier rejection; clipped M875 x profiles (from Apr 10 2025) corrected by their hourly
  offset from the line.  Slides: "Where Was the Beam? Effective POT and ICARUS Run 2" (Nov 2026).
  Code: SBND_Target_PathLength_Nov_2026/target_pathlength/devices/mwfom.py, effpot.py.
