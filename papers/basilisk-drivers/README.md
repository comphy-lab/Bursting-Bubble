# Basilisk drivers of the production runs

The runs at Bo = 0 and Oh = 0.02 to 0.05 used five versions of
`simulationCases/burstingBubble-drillResolution.c` that are not on `main`, and one that is.
This folder holds the five, the parameter file of each run, and a `params.h` that fits all five.

## Drivers

Each version adds to the one before it. SHA-256 (first 16 digits) of the file as it ran and as it is here:
only comments differ.

| File | What it does | Origin | As run | Here |
| --- | --- | --- | --- | --- |
| `driver-1.c` | jet tip logged; no separate limit below the jet base | commit 606c2ac, not on `main` | `9b105c7e3e3f14bd` | `b0476aac68d94672` |
| `driver-2.c` | as 1; velocity reset where small gas fragments are removed; the trigger waits until the base has left the axis | - | `3605924ed3fb7097` | `a48c5fecbd0f7746` |
| `driver-3.c` | as 2, with a lower finest level below the jet base | - | `19dfef6a28175a7f` | `3f535a0edcfd9d45` |
| `driver-4.c` | as 3, and the trigger also acts where the largest curvature sits at the base | - | `ea2ac72e823b633c` | `f8563930b70baebe` |
| `driver-5.c` | as 4, with removal of gas trapped below the base | - | `5741b47391859540` | `ac058b1af1076d48` |

## Runs

Cells: target number of cells per smallest radius of curvature of the interface before the jet forms (`drillNcellsK`).
Cap: finest level before the jet forms (`drillMaxlevelFocus`). After pinch: finest level after the first
drop has left the jet (`drillRelaxLevel`). Below base: finest level below the jet base (`drillMaxlevelBelow`).

| Parameters | Oh | Cells | Finest level | Cap | After pinch | Below base | Driver |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `oh0.020-a` | 0.02 | 20 | 15 | 13 | 10 | - | `driver-2.c` |
| `oh0.020-b` | 0.02 | 40 | 16 | 14 | 10 | - | `driver-2.c` |
| `oh0.020-c` | 0.02 | 5 | 15 | 15 | 14 | - | `driver-3.c` |
| `oh0.020-d` | 0.02 | 5 | 15 | 14 | 15 | 14 | `driver-3.c` |
| `oh0.025-a` | 0.025 | 5 | 15 | 15 | 14 | - | `driver-4.c` |
| `oh0.025-b` | 0.025 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` |
| `oh0.025-c` | 0.025 | 5 | 15 | 14 | 14 | 14 | `driver-4.c` |
| `oh0.027-a` | 0.027 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` |
| `oh0.028-a` | 0.028 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` |
| `oh0.030-a` | 0.03 | 5 | 16 | 14 | 10 | - | on `main`, commit e35ebdc |
| `oh0.030-b` | 0.03 | 5 | 17 | 15 | 10 | - | `driver-1.c` |
| `oh0.030-c` | 0.03 | 5 | 16 | 16 | 10 | 15 | `driver-3.c` |
| `oh0.030-d` | 0.03 | 5 | 18 | 16 | 10 | 15 | `driver-3.c` |
| `oh0.035-a` | 0.035 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` |
| `oh0.040-a` | 0.04 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` |
| `oh0.040-b` | 0.04 | 10 | 16 | 15 | 15 | 14 | `driver-5.c` |
| `oh0.040-c` | 0.04 | 10 | 16 | 16 | 16 | 14 | `driver-5.c` |
| `oh0.045-a` | 0.045 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` |
| `oh0.050-a` | 0.05 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` |

All runs have a gas-to-liquid viscosity ratio of 0.02 and a density ratio of 0.001. The files in `params/` are those
of the runs; only `CaseNo` is new. The logs of `oh0.030-a`, `oh0.035-a`
and `oh0.050-a` show one restart from a saved state each.

The driver aims at the number of cells in the table until it counts the jet as formed. It can do so shortly before closure, while the
lowest point of the cavity is still a ring; the level then follows the radius of that ring with five cells
(`drillNcellsJet`) unless `drillHoldMaxUntilTipPinch=1`.

## Repeat a run

The runs started at t = 0 in one process with OpenMP (24 to 96 threads), without the two stages of `runSimulation.sh`.
Start them in the same way: drivers 2 to 5 treat any start from a saved state as a restart, with another rule for when the
jet has formed. The compiler options below are those of the job script. For `oh0.030-d`, from the top of this repository:

    mkdir run && cd run
    cp ../papers/basilisk-drivers/{driver-3.c,params.h,params/oh0.030-d.params} ../src-local/adapt_wavelet_limited.h .
    cp -r ../simulationCases/DataFiles .
    qcc -O2 -Wall -disable-dimensions -fopenmp driver-3.c -o drill -lm
    OMP_NUM_THREADS=24 ./drill oh0.030-d.params

For `oh0.030-a` take the driver from the history of `main`:

    git show e35ebdc:simulationCases/burstingBubble-drillResolution.c > driver-0.c

All six drivers build in this way. As a test, `driver-4.c` with `oh0.025-b` was started again and compared with the log of the
run over the first 32 rows (steps 0 to 31): the time steps, the mesh levels and the jet base are the same; the kinetic energy agrees to 1.3 %;
in four rows the point of largest curvature is found at another place of the interface. No run was repeated to its end.

Do not start these drivers with MPI. A stop by `keStopMax` or `keStopMin` is then taken by one rank alone and the others
wait for ever; `main` has the correction since 7b99d47.

## Not recorded

- The Basilisk release of the runs. The scripts kept with them name v2026-01-13, but the copy that was installed was not noted.
  The compiler was GCC 13.3.0.
- The `params.h` of each run. The one here has the same parameters and defaults as the last one kept with the runs, and
  adds two checks and a few lines of output.
