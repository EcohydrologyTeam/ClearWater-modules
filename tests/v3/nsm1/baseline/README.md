# NSM1 demo baseline

`baseline_coupled_trajectory_alk100_dic24.nc` holds the trajectory of the coupled v3 NSM1 demo at the current defaults: 20 state and forcing variables at 5 cells for 4,320 substeps of 5 minutes, plus the initial condition. `tests/v3/nsm1/test_coupled_demo_parity.py` and `check_baseline_parity.py` compare the demo with it.

## Files

| File | Purpose |
|---|---|
| `baseline_coupled_trajectory_alk100_dic24.nc` | The baseline. It is the only data file in this folder that the tests read. |
| `capture_baseline_trajectory.py` | Runs the demo and writes `baseline_coupled_trajectory_<label>.nc`. |
| `check_baseline_parity.py` | Compares the demo with the baseline. Exit code 0 means identical, 1 means different, 2 means that the file was not found. |
| `benchmark_perf.py` | Times the demo with and without registry diagnostics. |
| `profile_perf.py` | Profiles the demo and writes `profile_perf.prof` and `profile_perf.txt`. |
| `v1_v3_nsm1_benchmark.py`, `v1_v3_tsm_benchmark.py` | Compare the speed and memory of v1 and v3. |

The demo starts with alkalinity 100 mg-CaCO3/L and DIC 24 mg-C/L at 20 deg C, which is pH 8.4.

## Commands

Run from the repository root:

```sh
pixi run --environment dev python tests/v3/nsm1/baseline/check_baseline_parity.py
pixi run --environment dev python tests/v3/nsm1/baseline/capture_baseline_trajectory.py <label>
```

## What the comparison checks

The values must be equal as `float64`, without a tolerance (`numpy.array_equal`). A difference in one cell at one substep fails the check, so it also detects changes in the order of floating-point operations.

## When to capture a new baseline

- A dependency version changes the floating-point results (numpy, xarray, netCDF4).
- A rate equation is changed on purpose.
- A default parameter or an initial condition of the demo is changed on purpose.

Use a new label, and change the file name in `test_coupled_demo_parity.py`, `check_baseline_parity.py` and this file.

## Effect of five settings on the demo

The table gives the largest absolute difference, over all cells and 4,320 substeps, between `baseline_coupled_trajectory_alk100_dic24.nc` and the demo with the listed setting. Reaeration settings given on `DOX` apply also to `N2` and `Carbon`.

| Current default | Other setting | DIC (mg-C/L) | DOC (mg-C/L) | DO (mg-O2/L) | Alkalinity (mg-CaCO3/L) | N2 (mg-N/L) | Other states |
|---|---|---|---|---|---|---|---|
| Hydrolysis of organic N adds alkalinity | `Alkalinity: use_OrgN_alkalinity = False` | 0.229 | 0 | 0 | 6.77 | 0 | 0 |
| Free CO2 fraction computed from alkalinity and DIC | `Carbon: FCO2 = 0.2` | 23.4 | 0 | 0 | 0 | 0 | 0 |
| SOD returns DIC | `Carbon: use_SedFlux = True, JDIC = 0` | 3.19 | 0 | 0 | 0 | 0 | 0 |
| Bed POM decay not added to DOC | `POM: pom_dissolution_to_doc = True` | 0.202 | 4.21 | 0.0379 | 0.00050 | 0.0000030 | 0.00012 (CBOD) or less |
| Reaeration from velocity and depth | `DOX: hydraulic_reaeration_option = 1, kah_20_user = 20` | 4.68 | 0.00077 | 2.49 | 0.0073 | 9.12 | 0.0088 (CBOD) or less |
| All five | all of the above | 23.4 | 4.21 | 2.49 | 6.77 | 9.12 | 0.0088 (CBOD) or less |
