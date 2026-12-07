# Running on the HSE cluster (cHARISMa, hpc.hse.ru)

The cluster runs Slurm on Rocky Linux 9. `run_server.sh` with `SLURM=1` submits every job of the plan as a
Slurm job of its own, with its own cores, memory and time limit (`res()` in the script). Phases are linked
by dependencies, so one command submits the whole plan. These are the cluster's rules this setup follows:

| cluster rule (hpc.hse.ru/support/instructions) | what we do |
|---|---|
| no computing on the login node | the login node only builds and submits |
| compute nodes have no internet | `hpc_setup.sh` (conda env, EAR clone, builds) runs on the login node |
| 24 h default wall time | every job gets its own `-t`, at most 6 days (the shifted hierarchy at 1.5M faces) |
| a job whose CPUs stay < 10% loaded for ~3 h can be cancelled | one Slurm job per run, so no idle cores waiting for the slowest run of a phase |
| Slurm does not schedule memory (nodes report 1 MB; `--mem` is rejected) | jobs ask for cores and time only; `MEM_PER_CORE_GB=16` reserves memory as extra cores (one per 16 GB, the type D ratio), off by default since those cores stay idle |
| the `test` partition: jobs up to 30 min, higher priority | the smoke test runs there |
| node types differ | `-C type_d` for every job: 2× Xeon Gold 6248R (48 cores), 768 GB. One CPU type for every timing |

## 0. Once: account, key, project

- Get the key `auth_key.pem` at https://lk.hpc.hse.ru/manage_access/ (it has a passphrase).
- On the Mac, add this to `~/.ssh/config` (replace `<login>` and the key path):

  ```
  Host hse-hpc
    HostName cluster.hpc.hse.ru
    Port 2222
    User <login>
    IdentityFile ~/keys/auth_key.pem
  ```

  Then make the key private: `chmod 600 ~/keys/auth_key.pem`, and check access: `ssh hse-hpc`.
- On the cluster, `mp` lists your project IDs (the `-A` account). `checkquota` shows your quota: the run
  needs ~200 GB. If home is too small, use a workspace for the whole checkout: `ws_allocate rg 30`, which
  makes `/scratch/ws/<login>-rg`, lives 30 days, and can be extended with `ws_extend rg 30`.
- Check the longest wall time each partition allows with `sinfo -o "%P %l"`. The plan asks for up to 6
  days per job (`res()` in `run_server.sh`). If the limit is lower, shorten those `t=` values.

## 1. Code and data

On the cluster (login node):

```bash
cd ~ && git clone https://github.com/arslan-yam/riemannian_geometry.git rg
```

Everything else comes from GitHub too, cloned by `hpc_setup.sh` in step 2:
- the UP-Oracle authors' code and their terrains (`yanyinzhao/UpdatedStructureTerrainCode` at 0ec6aec), which
  are the inputs of every experiment;
- EAR-Oracle (`ItakEjgo/weighted_distance_oracle` at 2343aa9).

Our DGG port, its shim headers and the two 100k-vertex DEMs are in this repository.
For later code changes: commit and push on the Mac, then `cd ~/rg && git pull` on the cluster.

## 2. Once: setup on the login node (~20–30 min)

This makes the conda environment `rg` (Python, numpy/scipy/matplotlib, CMake, CGAL, GMP, MPFR, GNU time),
clones UP-Oracle's code and terrains, clones, patches and builds EAR-Oracle, then builds our tools, DGG and
the UP-Oracle driver with the system GCC.

```bash
ssh hse-hpc
cd ~/rg && scripts/server/hpc_setup.sh 2>&1 | tee setup.log
```

It should end with `setup done`. Before every later session on the login node, load the environment:

```bash
cd ~/rg && source scripts/server/hpc_env.sh
```

## 3. Smoke test (one 4-core job, a few minutes)

```bash
SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh smoke
```

Wait for it (`squeue -u $USER`), then check its output: it should say `12 finished, 0 failed` and no
"not complete".

```bash
cat results/server/logs/slurm/smoke.*.out
```

## 4. The whole plan (260 jobs; roughly 4,000–5,000 core-hours)

```bash
SLURM=1 SLURM_ACCOUNT=<project> THREAD_COUNTS="8 16 32 48" SOLVER_MEM_GB=150 scripts/server/run_server.sh prepare truth ours caps curve ablation solvers weighted scale proximity threads poi competitors small 2>&1 | tee results/server/submit.log
```

This returns at once. Every job of `ours` … `small` waits for all prepare and truth jobs (`afterany`).
`weighted` also waits for its Steiner reference, and the EAR scoring waits for the EAR runs.
`THREAD_COUNTS` stops at 48, the core count of a type D node (`--exclusive` is not allowed here; the 48-thread job
fills a node by its core count).

How long it takes depends on the queue. The longest jobs are the 2.5M-face builds (2–3 days) and EAR-Oracle
(up to its 72 h timeout).

## 4b. Added later: obstacles and NeuroGF (submitted on their own)

These two phases reuse what the main run already made: the prepared meshes, and for NeuroGF the exported
queries. They use their own binaries in `cpp/bin2`, so the main run's `cpp/bin` stays as its queued jobs
expect.

| phase | what | jobs |
|---|---|---|
| `obstacles` | holes in TJ and GI at 500k faces (disks covering 5 / 10 / 20%, six walls with gaps): truth, our index (+ detour bands), MMP vs VTP, EAR-Oracle, DGG | 96 CPU jobs |
| `neurogf` | NeuroGF on the six 500k terrains, TJ at 1M and the 8 obstacle meshes: training data (CPU, 16 threads), then training and scoring on one V100; plus two fairness checks on TJ 500k (the exact distance-to-surface targets, and 800 instead of 400 epochs) | 15 CPU + 17 GPU jobs |
| `proxpoi` | kNN and range queries in UP-Oracle's setting: their POI files (50, 500, 2500) on the six 500k terrains. Ours (certified, on an index of the POIs) against the UP-Oracle family answering every query-POI pair; tools in `cpp/bin2` (`make -C cpp BIN=bin2 bin2/proximity bin2/upo_static`) | 54 CPU jobs |
| `proxdgg` | DGG on the `proxpoi` kNN and range queries: one graph per terrain and ε (10⁻³, 10⁻⁴), then an early-stopping Dijkstra per query for 50, 500 and 2500 POIs; needs `make -C cpp BIN=bin2 bin2/dgg_knn` | 12 CPU jobs |
| `rerun` | 19 Oct fixes: EAR-Oracle again (the authors' grid of 256 boxes, sp 5 and 7) on the main and obstacle meshes, plus a reproduction check on the authors' GunnisonForest; UP-Oracle at the authors' ε = 0.25 for 500 and 2500 POIs; DGG with the early-exit timing only with `RERUN_DGG=1` | 60 CPU jobs |

Once (login node, ~10 min): the `ngf` environment (PyTorch with CUDA) and `cpp/bin2`.

```bash
cd ~/rg && git pull && scripts/server/hpc_setup_neurogf.sh 2>&1 | tee setup_ngf.log
```

It should end with `neurogf setup done`. Then run a smoke test of both phases on the 1,058-face terrain
(a few minutes once the jobs start; one of them is a GPU job):

```bash
source scripts/server/hpc_env.sh && SMOKE2=1 RG_OUT=results/server/smoke2 SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh obstacles neurogf
```

When `squeue -u $USER` no longer shows `obst.*` or `ngf*` jobs, check the result:

```bash
python3 scripts/server/status.py results/server/smoke2
```

Expect no failures, and `neurogf.*.json` files in `results/server/smoke2`. Then submit both phases:

```bash
SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh obstacles neurogf 2>&1 | tee -a results/server/submit.log
```

Results:
- obstacle runs: `obst.ours.*`, `obst.onthefly.*`, `obst.ear.*` and `obst.dgg.*`;
- NeuroGF: `neurogf.<mesh>.json`, with the errors per set and by detour band, query time on one CPU thread
  and batched on the GPU, model size, training time and the GPU name.

## 4c. Review experiments (`review` phase, November 2026)

These are the extra runs the November 2026 review asked for: DGG point-to-point, kNN, CH and hub labels; exact-landmark intervals; adversarial TJ variants; build repeats; strict soundness counters. They need the
`prepare`/`truth`/`competitors` outputs already in `results/server` (meshes, truth caches, `comp/*.V2V.*`),
and the tools in `cpp/bin2`:

```bash
cd ~/rg && git pull && source scripts/server/hpc_env.sh && make -C cpp -j8 BIN=bin2 all dgg bin2/landmark_bench
```

Submit everything (about 70 jobs; they start at once, except the kNN jobs, which wait for `rv.proxexp.*`, and the adversarial chain make → truth → index):

```bash
SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh review 2>&1 | tee -a results/server/submit_review.log
```

One part only: `REVIEW_PARTS="landmark adv" SLURM=1 ...`. Expected wall times on type_d:
- `rv.proxexp.*`, `rv.dgg.bench.*` and `rv.dgg.knn.*`: minutes to about 1 h.
- `rv.ch.*`: up to 40 h (`CH_HOURS`; the contraction stalls on the dense DGG graph, so expect a time-limited core).
- `rv.pll.*`: up to 72 h (`PLL_HOURS`). A run that hits the limit writes `"complete": false` and the hubs done so far.
- `rv.lm.*`: 1–2 days, for the 2,048 exact sweeps.
- `rv.adv.ours.*`: 1–5 days.
- `rv.rep*`: like the main `ours` runs.

Two parts are not in the default list and are submitted by name:

- `advvtp`: the cluster terrain with VTP for labels and reference, plus one cap-64 build with MMP labels whose every
  sweep is repeated by VTP (`--cross-check 1`), 3 jobs after its truth job.
- `followup`: TJ and GI again, 8 jobs of 1–2 days. Uncapped and cap 64 time 1M independent random pairs in one pass
  and sweep one cut in 20 with both solvers. Cap 64 and cap 16 use δ tails (`--tail-eps delta`) and log every refined
  pair.

- `decisions`: every method answers the 100 queries × 10,000 objects of the proximity runs pair by pair, and
  `scripts/server/decisions.py` scores the answers as go/no-go, coverage and dispatch decisions.
  - Six terrains: ours (uncapped and cap 64, 16-thread builds of about 2 h) and DGG (1e-3 and 1e-4, minutes).
  - TJ and GI only: landmarks (64, 256 and 1,024; about 2 h) and SEP (about 3 h).
  - One scoring job per terrain writes `review/decisions.<T>.json` (scored on the pre-fix truth: superseded by `proxfix`, deleted).
  - It needs `comp/prox.<T>.pairs` from `proxexp` and the tools rebuilt:
    `make -C cpp -j8 BIN=bin2 all dgg bin2/landmark_bench bin2/sep_bench`.

```bash
REVIEW_PARTS="advvtp followup decisions" SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh review 2>&1 | tee -a results/server/submit_review.log
```

`proxfix` (not in the default list) recomputes the proximity truth with the fixed VTP (the `<M>.prox` caches predate
the 26 Oct fix) and rescores the decision workload from the dumps already in `review/dec`, into
`review/decisions2.<T>.json`. One proximity job (VTP sweeps only, minutes) and one scoring job per terrain:

```bash
REVIEW_PARTS="proxfix" SLURM=1 SLURM_ACCOUNT=<project> scripts/server/run_server.sh review 2>&1 | tee -a results/server/submit_review.log
```

Results go to `results/server/review/`. The tables are produced on the Mac:

```bash
python3 scripts/server/review_summary.py > notes/review_results.md
python3 scripts/server/manifest.py --md notes/manifest.md
```

## 5. Monitoring

```bash
squeue -u $USER                                   # pending and running jobs (or: mj)
python3 scripts/server/status.py                  # finished / failed jobs, wall time, peak RAM, incomplete JSON
sacct -u $USER -S today --format=JobName%40,State,Elapsed,MaxRSS,ReqMem
tail -3 results/server/logs/<job>.log             # what one job is doing
```

## 6. If a job fails

- Read `results/server/logs/<job>.log` and `.time`, plus the Slurm file `logs/slurm/<job>.<id>.out`. An
  `OUT_OF_MEMORY` or `TIMEOUT` in `sacct` means its `--mem` or `-t` was too small.
- Resubmit the one job: `sbatch results/server/logs/slurm/<job>.sbatch`. You can edit its `#SBATCH` lines
  first, for example to raise `--mem`. The truth caches are reused.
- Cancel everything: `scancel -u $USER`.
- The multithreaded jobs (`prox.*`, `weighted.*.t16`, `threads.*`) answer their queries on one thread after
  the parallel build. If the cluster emails a low-load warning about one of them, that is why. A
  cancelled one can be resubmitted as above.
- Maintenance is the last working day of each month (the next one is Mon 30 Nov 2026): running jobs are killed
  and requeued from the start. Submit so that the 3–6 day jobs end before it.

## 7. Copy the results back (on the Mac)

```bash
rsync -av hse-hpc:rg/results/server/ results/server/ --exclude /meshes/ --exclude ngf/ --exclude 'dgg/*/*.binary' --exclude 'dgg/*/*.off' --exclude review/work/
```

The partial JSON files are valid, so you can copy while jobs are still running. Copy the results back before
the files expire: workspaces after 30 days (plus extensions), home 3 months after the project ends.
