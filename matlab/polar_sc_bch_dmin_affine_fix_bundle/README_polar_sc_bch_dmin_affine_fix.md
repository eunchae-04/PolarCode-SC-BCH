# Polar SC+BCH d_min pattern enumeration fix

## Why the previous script failed

The prior `enumerateDminPatterns/dfs` routine recursively tried combinations across the Polar information set. Even though only 32, 128, or 64 minimum-weight patterns were required, the search could visit more than 50 million partial branches. Increasing `maxDminSearchNodes` would only postpone the same problem.

## What changed

The new implementation uses the structured affine-subspace / RREF parameterization corresponding to the count used in the supplied `polar_dmin.c` source. For a leading index `i`, let `P` be the set of one-bit positions of `i`, and `Q` its zero-bit positions. The number of free parameters is:

`(n - r) + inv(i)`

where `r = popcount(i)` and `inv(i)` counts pairs `p in P`, `q in Q` with `q > p`. Thus the number of candidates is generated directly as `2^((n-r)+inv(i))`, rather than by DFS over all information bits. Each generated candidate is then checked to ensure:

1. its Delta-u support is entirely within the information set A;
2. the first nonzero Delta-u position is exactly the CSV leading index;
3. its Polar-encoded word has Hamming weight exactly `d_min`;
4. the number of distinct generated patterns equals the CSV count.

The implementation also checks both closure conditions used by the supplied C code before applying this count formula.

## Included files

- `polar_sc_bch_dmin_study_Cmatched_affine.m`: full simulation script with progress logs and structured pattern generation.
- `enumerateDminPatternsAffine.m`: standalone exact pattern generator.
- `verify_dmin_patterns_affine.m`: pattern-only verification; does not run Monte Carlo.
- `polar_info_sets.mat`: information sets previously generated from the supplied C reliability construction.

## Run order in MATLAB

Run from the project's `matlab` directory:

```matlab
cd('C:\Users\user\OneDrive\바탕 화면\대학원\Polar-Code (BHC Code)\Polar-SC-BCH-Flip\matlab');
run('verify_dmin_patterns_affine.m');
```

Expected verification rows:

- N=256, CSV index 225 -> zero-based lead 224, 32 patterns, d_min=8.
- N=512, CSV index 417 -> zero-based lead 416, 128 patterns, d_min=8.
- N=512, CSV index 449 -> zero-based lead 448, 64 patterns, d_min=8.

If all report PASS, run the full experiment:

```matlab
run('polar_sc_bch_dmin_study_Cmatched_affine.m');
```

The CSV folder is automatically sought in `../src_c/results-polar_dmin` or `matlab/results-polar_dmin`. Keep `polar_info_sets.mat`, the two MATLAB `.m` helper files, and the main script in the `matlab` folder.

## Important limitation

The structured pattern generator is validated against the information sets and the d_min/count rows from the supplied C program. This does not validate the placeholder CRC-8, the shortened Hamming t=1 BCH implementation, or the full Monte Carlo decoder. Those still need to be replaced/checked against the project's actual BCH and CRC specification before treating BLER curves as research results. MATLAB was not available in the authoring runtime, so the `.m` files were not executed by MATLAB here; the combinatorial enumeration was independently checked with a separate implementation and reproduced the expected counts 32, 128, and 64, with all patterns encoding to weight 8.
