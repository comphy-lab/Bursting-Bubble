# Basilisk drivers of the production runs

The runs at Bo = 0 and Oh = 0.02 to 0.05 used five versions of
`simulationCases/burstingBubble-drillResolution.c` that were never on `main` under that name, and one that was.
This folder holds the five, the programs of the runs that were carried on at level 12 and 13, the versions of the
header `params.h`, the parameter file of each run and the job script.

Basilisk: **v2026-07-20** from [comphy-lab/basilisk-C](https://github.com/comphy-lab/basilisk-C/releases), GCC 13.3.0.
The job script of the runs names v2026-01-13; that is wrong. See [How the versions were found](#how-the-versions-were-found).

## Files

SHA-256 (first 16 digits) of each file as it ran and as it is here. Only comments differ, unless the table says more.
Each driver adds to the one before it.

| File | What it does | Origin | As run | Here |
| --- | --- | --- | --- | --- |
| `driver-1.c` | jet tip logged; no separate limit below the jet base | commit 606c2ac, not on `main` | `9b105c7e3e3f14bd` | `2eb045a608dad16b` |
| `driver-2.c` | as 1; velocity reset where small gas fragments are removed; the trigger waits until the base has left the axis | - | `3605924ed3fb7097` | `6b0e27b97bb7c539` |
| `driver-3.c` | as 2, with a lower finest level below the jet base | - | `19dfef6a28175a7f` | `c0576d6f6631b693` |
| `driver-4.c` | as 3, and the trigger also acts where the largest curvature sits at the base | - | `ea2ac72e823b633c` | `419c462d1ad035b7` |
| `driver-5.c` | as 4, with removal of gas trapped below the base | - | `5741b47391859540` | `fb5dfad51c515056` |

| File | What it is | As run | Here |
| --- | --- | --- | --- |
| `params-1.h` | parameters, as in commit 606c2ac | `108a64a11ce7315d` | `ce7c27aefcd7487d` |
| `params-2.h` | as 1, and the lower finest level below the jet base | `a46bd3372d787690` | `fe390e75e95b39e5` |
| `params-3.h` | as 2, and the removal of gas trapped below the base | `7a5b48acfcd5c2ce` | `1f0ce728c9406842` |
| `params-4.h` | as 3, with more checks; for the runs carried on at level 12 and 13 | `0f1895e83cb35e43` | `82dfcd8db355c653` |
| `continued-1/wide.c` | runs carried on at Oh 0.025, 0.030, 0.035 | `b6d6abba4df20f3f` | `2f7662cd8c3db73e` |
| `continued-1/jetbase.h` | its header, writes the jet base at every step | `e8d81a55067c0b3b` | `498bc3ec0e1ced83` |
| `continued-2/wide.c` | the same at Oh 0.027, 0.040, 0.045, 0.050, with more output | `c1a6899fa138de21` | `38ffa6ff29de59eb` |
| `continued-2/jetbase.h` | its header | `74c5ddde0045be60` | `0b71e267a8cfbcd0` |
| `job.sbatch` | job script, last version, without the names of cluster, queue and account | `b8a6cfc6a3192685` | `92ae5826bd63987e` |

`../../src-local/adapt_wavelet_limited.h` is the file of the runs, unchanged (sha256 16564742e0608376).

## Runs

Cells: target number of cells per smallest radius of curvature of the interface before the jet forms (`drillNcellsK`).
Cap: finest level before the jet forms (`drillMaxlevelFocus`). After pinch: finest level after the first
drop has left the jet (`drillRelaxLevel`). Below base: finest level below the jet base (`drillMaxlevelBelow`).
Basilisk v2026-07-20 and the header in the table are proved for each of these runs.

| Parameters | Oh | Cells | Finest level | Cap | After pinch | Below base | Driver | Header | Threads |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `oh0.020-a` | 0.02 | 20 | 15 | 13 | 10 | - | `driver-2.c` | `params-1.h` | 24 |
| `oh0.020-b` | 0.02 | 40 | 16 | 14 | 10 | - | `driver-2.c` | `params-1.h` | 24 |
| `oh0.020-c` | 0.02 | 5 | 15 | 15 | 14 | - | `driver-3.c` | `params-2.h` | 48 |
| `oh0.020-d` | 0.02 | 5 | 15 | 14 | 15 | 14 | `driver-3.c` | `params-2.h` | 48 |
| `oh0.025-a` | 0.025 | 5 | 15 | 15 | 14 | - | `driver-4.c` | `params-2.h` | 48 |
| `oh0.025-b` | 0.025 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` | `params-2.h` | 48 |
| `oh0.025-c` | 0.025 | 5 | 15 | 14 | 14 | 14 | `driver-4.c` | `params-2.h` | 48 |
| `oh0.027-a` | 0.027 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` | `params-2.h` | 48 |
| `oh0.028-a` | 0.028 | 5 | 15 | 15 | 14 | 14 | `driver-4.c` | `params-2.h` | 48 |
| `oh0.030-a` | 0.03 | 5 | 16 | 14 | 10 | - | on `main`, commit e35ebdc | of commit e35ebdc | not recorded |
| `oh0.030-b` | 0.03 | 5 | 17 | 15 | 10 | - | `driver-1.c` | `params-1.h` | 24 |
| `oh0.030-c` | 0.03 | 5 | 16 | 16 | 10 | 15 | `driver-3.c` | `params-2.h` | 24 |
| `oh0.030-d` | 0.03 | 5 | 18 | 16 | 10 | 15 | `driver-3.c` | `params-2.h` | 24 |
| `oh0.035-a` | 0.035 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` | `params-2.h` | 96 |
| `oh0.040-a` | 0.04 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` | `params-2.h` | 96 |
| `oh0.040-b` | 0.04 | 10 | 16 | 15 | 15 | 14 | `driver-5.c` | `params-3.h` | 96 |
| `oh0.040-c` | 0.04 | 10 | 16 | 16 | 16 | 14 | `driver-5.c` | `params-3.h` | 96 |
| `oh0.045-a` | 0.045 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` | `params-2.h` | 96 |
| `oh0.050-a` | 0.05 | 10 | 15 | 15 | 15 | 14 | `driver-4.c` | `params-2.h` | 96 |

All runs have a gas-to-liquid viscosity ratio of 0.02 and a density ratio of 0.001. The files in `params/` are those
of the runs; only `CaseNo` is not: it was set to 1000 everywhere. It only numbers a run: the driver writes it into the head of a log and nothing else
depends on it. `job.sbatch` names the run folder after the number you give it. The logs of `oh0.030-a`, `oh0.035-a`
and `oh0.050-a` show one restart from a saved state each.

The driver aims at the number of cells in the table until it counts the jet as formed. It can do so shortly before closure, while the
lowest point of the cavity is still a ring; the level then follows the radius of that ring with five cells
(`drillNcellsJet`) unless `drillHoldMaxUntilTipPinch=1`.

## Repeat a run

The runs started at t = 0 in one process with OpenMP, without the two stages of `runSimulation.sh`.
Start them in the same way: drivers 2 to 5 treat any start from a saved state as a restart, with another rule for when the
jet has formed. For `oh0.030-d`, from the top of this repository:

    mkdir run && cd run
    cp ../papers/basilisk-drivers/{driver-3.c,params/oh0.030-d.params} ../src-local/adapt_wavelet_limited.h .
    cp ../papers/basilisk-drivers/params-2.h params.h
    cp -r ../simulationCases/DataFiles .
    mkdir intermediate
    qcc -O2 -Wall -disable-dimensions -fopenmp driver-3.c -o drill -lm
    OMP_NUM_THREADS=24 ./drill oh0.030-d.params

For `oh0.030-a` take the driver from the history of `main`, and the header of the same commit:

    git show e35ebdc:simulationCases/burstingBubble-drillResolution.c > driver-0.c
    git show e35ebdc:src-local/params.h > params.h

The runs took from hours to days on 24 to 96 cores. With more than one thread the sums over the cells are added in an order that
changes from run to run, so that a repeat is not equal bit by bit.

Do not start these drivers with MPI. A stop by `keStopMax` or `keStopMin` is then taken by one rank alone and the others
wait for ever; `main` has the correction since 7b99d47.

## State at t = 0 of the hybrid jets

Every run of [bursting-bubble-hybrid](https://github.com/comphy-lab/bursting-bubble-hybrid) with 5 to 20 cells starts from one
stored state. It is the first state that `driver-4.c` writes with `oh0.035-a.params`: build it as above, start it with one
thread, and take `intermediate/snapshot-0.000000`. Made again in this way it is the same file, byte for byte
(sha256 f6ce373baced9e64bf991c25aadd29f7c37a5e5701caa8a3b412446f446934d6, 10 MB, within a minute).

## Runs carried on at level 12 and 13

They start from a saved state of a run above, after closure of the neck, with `drillstate` set to `1 1 1 1`, and ran with MPI on
8 processes. Basilisk v2026-05-21 and GCC 11.2.0 (probable: installed for other runs in the same place, where it is proved).

| Parameters | From | Start at r_j | Our state, t | Options of `qcc` |
| --- | --- | --- | --- | --- |
| `continued-1/oh0.025-L12`, `-L13` | `oh0.025-b` | 0.083 | 0.495156 | `-DTAU1=0.9871633 -DTAU2=1.4871633` |
| `continued-1/oh0.030-L13` | `oh0.030-a` | 0.087 | 0.501914 | `-DTAU1=0.9938975 -DTAU2=1.4938975` |
| `continued-1/oh0.035-L12`, `-L13` | `oh0.035-a` | 0.086 | 0.504141 | `-DTAU1=0.9961610 -DTAU2=1.4961610` |
| `continued-2/oh0.027-L12` | `oh0.027-a` | 0.085 | 0.497891 | `-DROLL=250` |
| `continued-2/oh0.040-L13` | `oh0.040-a` | 0.039 | 0.504375 | `-DROLL=250` |
| `continued-2/oh0.040-L12` | `oh0.040-L13` | 0.101 | 0.512037 | `-DROLL=250` |
| `continued-2/oh0.045-L12` | `oh0.045-a` | 0.083 | 0.515000 | `-DROLL=250` |
| `continued-2/oh0.050-L12` | `oh0.050-a` | 0.080 | 0.520625 | `-DROLL=250` |

`TAU1` and `TAU2` are the times 0.5 and 1 after closure of the neck of that run, for the late frames of Fig. 2: put in your own time of closure. In `continued-1` the state is the one
0.008 after closure.

Take the saved state of your run of the column "From" nearest to this r_j. In its `log`, t is column 3 and the radius of the jet base column 8. In the folder of that run, this
gives the time at which r_j passed 0.083, and then the stored file nearest to that time:

    T=$(awk '$3+0 > 0 && $8+0 > 0 && $8+0 < 0.083 {t = $3} END {print t}' log)
    ls intermediate/snapshot-* | awk -F- -v t=$T '{d = $NF - t; if (d < 0) d = -d; if (NR == 1 || d < m) {m = d; f = $0}} END {print f}'

Then, for `oh0.025-L12`, from the top of this repository, with STATE the file `intermediate/snapshot-TIME` of that run:

    mkdir late && cd late
    cp ../papers/basilisk-drivers/continued-1/{wide.c,jetbase.h} ../src-local/adapt_wavelet_limited.h .
    cp ../papers/basilisk-drivers/params-4.h params.h
    cp ../papers/basilisk-drivers/continued-1/oh0.025-L12.params case.params
    CC99='mpicc -std=gnu99' qcc -D_DEFAULT_SOURCE=1 -D_MPI=1 -O2 -disable-dimensions -I. -DTAU1=0.9871633 -DTAU2=1.4871633 wide.c -o wide -lm
    cp STATE restart
    echo "1 1 1 1" > drillstate
    mpirun -np 8 ./wide case.params

It stops at `tmax`. Started again with the same command it goes on from the last `restart`, which it writes every `ROLL` steps (1000 if not set).
`oh0.040-L12` starts from a `restart` of `oh0.040-L13`: put `0.5100` in a file `keepfrom` in the folder of that run, and it keeps the first `restart` after that time under the name `keep`.

## Frames near closure, repeated from a saved state

Figs. 2 and 3 show one frame at 1e-4 before or after closure, between two saved states of the run. A short stretch was run
again with the driver, header and release of that run, and with `tsnap`, `tmax` and `drillTsnapMinFactor` changed; `repeated/` holds the
parameter files.

| Parameters | Driver, header | State, time from closure | Our t | `drillstate` | Frame used |
| --- | --- | --- | --- | --- | --- |
| `repeated/oh0.025-b` | `driver-4.c`, `params-2.h` | 1.3e-4 before | 0.487031 | `1 0 0 1` | `snapshot-0.487061` |
| `repeated/oh0.030-b` | `driver-1.c`, `params-1.h` | 5e-5 after | 0.493945 | `0 0 0` | `snapshot-0.493984` |
| `repeated/oh0.035-a` | `driver-4.c`, `params-2.h` | 1.5e-4 before | 0.496016 | `0 1 0 1` | `snapshot-0.496064` |

Closure was at t = 0.4871633, 0.4938975 and 0.4961610. With another number of threads it differs a little: take the stored state nearest to the same time from your closure (the
second command above, with that time as `T`), and shift `tmax` by the difference. Build as in "Repeat a run", in a new folder; then, for `repeated/oh0.025-b`, with STATE that saved state:

    cp ../papers/basilisk-drivers/repeated/oh0.025-b.params case.params
    cp STATE restart
    echo "1 0 0 1" > drillstate
    OMP_NUM_THREADS=48 ./drill case.params

It writes a frame every 1e-5; take the one nearest to 1e-4 before closure (after it at Oh 0.030).

## How the versions were found

The executables of all these runs are kept, outside this repository: six different ones for 19 runs. Each was built again from the driver, a
release of Basilisk, a header and GCC 13.3.0, and compared with the one that ran, function by function. With v2026-07-20 and
the header in the table all 584 functions are equal, but for 11 or 12 that depend on the C library of the system. With v2026-01-13, the release
the scripts name, only half of them are.

The logs do not name the header of a run. That `params-2.h` belongs to 13 of them follows from the executables, which come out equal with
it, and from the dates of the runs.

Between v2026-01-13 and v2026-07-20 the files used here differ in how Basilisk keeps track of boundary values, in output and in support for
graphics cards. Reading them shows no changed formula; a test is in the next section.

## Tests

All six drivers build as above. The state at t = 0 comes back byte for byte, with both releases named above.
