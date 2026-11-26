# Verification Code for Frobenius-Exponent Parameterization Experiments

This repository contains the Magma code and the recorded output for the
experimental verification reported in the accompanying manuscript
(anonymous submission).

## Contents

- `verify_pylon_aim.m` — self-contained Magma script implementing all
  parameter searches and verification procedures.
- `verification_results.txt` — the recorded output of one complete run
  (Magma V2.28-3).

## What the script verifies

1. **Exhaustive parameter searches.** Enumeration of all admissible
   parameters reproduces the optimal parameter choices and Boolean-degree
   bounds reported in the paper for all Pylon modelings (eight cases), the
   original AIM variants (AIM-I/III/V), and the modified AIM2 variants
   without input constants (three cases), together with the corresponding
   complexity estimates under the declared normalization.
2. **Reduced-field instances.** Exact Boolean (ANF) degrees are computed
   for reduced instances: Pylon over GF(2^13), AIM over GF(2^8), and AIM2
   without input constants over GF(2^8). The measured degrees match the
   predicted bounds (6, 4, and 6, respectively).
3. **Preimage recovery.** In each reduced instance, root enumeration of
   the resulting univariate equation recovers the planted secret input,
   which is confirmed by evaluating the original construction.

Reduced instances use randomly generated dense invertible linear layers in
place of the concrete Pylon linear layers, since the parameterization and
the degree bounds depend only on linearity, not on the specific layers.

## Requirements and usage

Requires Magma (developed and tested with V2.28-3). Run:

```
magma verify_pylon_aim.m
```

A complete run takes under one minute on a desktop machine (about 37 s CPU
time in the recorded run).

## License

The code is provided for review purposes.
