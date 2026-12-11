# Polar SC+BCH d_min experiment — same-folder layout

This version matches the directory layout where the MAT file, the `results-polar_dmin` folder, and the MATLAB scripts are direct children of the same `matlab` folder.

Expected layout:

```text
matlab/
  polar_info_sets.mat
  results-polar_dmin/
    dmin_N256_R1_3.csv
    dmin_N512_R1_2.csv
    (the other d_min CSV files may also be present)
  enumerateDminPatternsAffine.m
  verify_dmin_patterns_affine.m
  polar_sc_bch_dmin_study_Cmatched_affine.m
```

## Run

The scripts construct paths relative to their own file locations using `mfilename('fullpath')`, not the MATLAB Current Folder. Therefore, they can be launched while another folder is selected.

First verify the minimum-weight patterns:

```matlab
run('C:/.../matlab/verify_dmin_patterns_affine.m')
```

Then run the simulation:

```matlab
run('C:/.../matlab/polar_sc_bch_dmin_study_Cmatched_affine.m')
```

Or change MATLAB's Current Folder to `matlab` and run the filenames directly.

The main script reads:

- `polar_info_sets.mat` from the same folder as the main `.m` file.
- `results-polar_dmin/dmin_N256_R1_3.csv` and `results-polar_dmin/dmin_N512_R1_2.csv` from the same folder.
- `enumerateDminPatternsAffine.m` from the same folder.

It writes the results CSV and pattern-cache MAT files into that same `matlab` folder.

## Important research caveat

This is still the prototype implementation. The BCH t=1 shortened-Hamming implementation and CRC-8 polynomial in the main MATLAB file are placeholders. They must be replaced with the exact BCH and CRC definitions used in the target research implementation before treating BLER results as final research results. The path changes do not validate the complete communication simulation.
