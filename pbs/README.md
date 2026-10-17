# Running the analysis on a PBS Pro cluster

Five stages, alternating. Two of them need the internet and run on a
login node; three are submitted with `qsub`.

```
 login    1. 01_download.sh    GEO + GENCODE into data/
 qsub     2. 02_analysis.sh    product tensor -> the gene lists
 qsub     3. 03_atac.sh        peak->gene, the six-mode tensor
 login    4. 04_enrichr.sh     Enrichr over the gene lists
 qsub     5. 05_output.sh      tables, figures, verification
```

The order matters: **Enrichr comes after the product tensor, not
before it.** It reads the gene lists that step 2 writes.

Everything is resumable. A job killed by walltime is restarted by
resubmitting that one job — finished work is cached and is not
recomputed.

---

## 0. Once: check the settings

Open `pbs/site.conf`. It is the only file with anything site-specific
in it.

```sh
qstat -Q                  # the queues you may use
qstat -Qf SMALL           # its walltime and memory ceilings
```

Set `QUEUE`, the three `SELECT_*` lines and the three `WALL_*` lines to
match. `setup_env` must leave `Rscript` on the path on a *compute*
node — source conda's own profile script by full path rather than
`~/.bashrc`, which returns early in a batch shell.

Check the repository is where you think it is:

```sh
cd <the repository> && ls R/ pbs/
```

---

## 1. Login node: download

```sh
nohup bash pbs/01_download.sh > pbs/01_download.log 2>&1 &
tail -f pbs/01_download.log
```

A few minutes. Every file is integrity-checked on arrival (`gzip -t`,
`unzip -t`), so a transfer that stops halfway fails here rather than
three scripts later. Transfers resume and are retried four times; a
damaged file already in `data/` is detected and fetched again.

Done when the log ends with `all inputs present and intact in data/`.

---

## 2. Submit the two compute jobs

```sh
bash pbs/submit_compute.sh
```

That script calls `qsub` twice, passing the resources from `site.conf`
and linking the jobs with `-W depend=afterok`. It prints the job IDs.

To submit one by hand instead — note that the resources are **not** in
the `#PBS` headers, so they have to be on the command line:

```sh
qsub -q SMALL -l select=1:ncpus=4:mem=32gb -l walltime=04:00:00 \
     pbs/02_analysis.sh
```

The extension is irrelevant to PBS — `qsub` runs whatever shell script
you hand it. These are named `.sh` because that is what the job's output
files get named after (`02_analysis.sh.o5187614`).

| job | does | wants |
|---|---|---|
| `02_analysis.sh` | 02, 03, 05, 06 — the product tensor, Tables 1, 2, 3, 5 | 4 cores, 32 gb |
| `03_atac.sh` | 04 — peak→gene and the six-mode tensor, Table 4 | 12 cores, 32 gb |
| `05_output.sh` | 08, 09, 09b, 10 — tables, figures, verification | 4 cores, 16 gb |

ATAC is a separate job because it is the memory peak: the GENCODE pass
and the `foverlaps` against the peak matrix.

---

## 3. Login node: Enrichr

As soon as **02_analysis** has finished — `results/genes/` is full —
start this. It does not wait for `03_atac`, so the two can overlap.

```sh
nohup bash pbs/04_enrichr.sh > pbs/04_enrichr.log 2>&1 &
tail -f pbs/04_enrichr.log
```

30–60 minutes: 450 requests at one per second by design. If the login
node kills it, run the same command again — responses already on disk
are not requested twice.

---

## 4. Submit the last job

Once `03_atac` has finished and Enrichr is done:

```sh
bash pbs/submit_output.sh
```

It refuses to submit if either input is missing.

These four steps are light — no network, no large memory, a minute or
two of CPU — so if the queue is busy, or if the compute nodes give R
trouble over its temporary directory, run them on the login node
instead and skip the job entirely:

```sh
export TMPDIR="$HOME/tmp"; mkdir -p "$TMPDIR"
for s in R/08_tables.R R/09_figures.R R/09b_sigma_figure.R R/10_verify.R; do
  echo "===== $s ====="; Rscript "$s" || break
done
```

---

## 5. Watch

```sh
qstat -u $USER
tail -f pbs/02_analysis.log
```

`S` is the state column: `Q` queued, `R` running, `F` finished. After a
job finishes, `qstat -xu $USER | tail` shows what it asked for and how
long it took — use that to tighten `site.conf` for next time.

---

## 6. Did it work?

The last step of the last job is `R/10_verify.R`, which recomputes every
number printed in the paper and compares it with
`inst/expected_values.csv`. It exits non-zero on any mismatch, so the
job's exit status is the answer.

```sh
tail -40 pbs/05_output.log
```

```
n_genes                  14685        14685  ok
CRS3_3h_n                 1167         1167  ok
repl_0min_ratio           1.01         1.01  ok
cls_SAME_only               74           74  ok
...
All checks pass: this pipeline reproduces the paper.
```

Anything other than that last line means the output is not the
published result. The failing rows name what disagrees.

---

## When something goes wrong

**`conda: command not found`** — `setup_env` did not work on the compute
node. Use the full path to `conda.sh`; `~/.bashrc` is not enough in a
batch shell.

**`_CONDA_PYTHON_SYSCONFIGDATA_NAME_USED: unbound variable`** — `set -u`
was in force while conda ran. Activating an environment that is already
active makes conda deactivate it first, and its gcc hook reads unset
variables. `setup_env` turns `set -u` off around the activation and puts
it back; if you write your own, do the same.

**`DAMAGED ...` in the download log** — normal, and the point of the
check: the file in `data/` failed its integrity test and is being
fetched again. Only `could not get this file` after four attempts is a
failure.

**`cannot open URL ... 404`** — GEO renamed a supplementary file. Open
the series page printed in the error and correct the URL in
`R/01_download.R`. The brain RNA matrix in particular is distributed as
a `.zip`, not a `.gz`.

**`no gene lists in results/genes/`** — `04_enrichr.sh` was started
before `02_analysis` finished. Wait for it.

**`Fatal error: cannot create 'R_TempDir'`** — R had no writable
temporary directory. On a compute node `TMPDIR` is sometimes unset,
points at a per-job directory that no longer exists, or sits on a full
filesystem. `setup_env` tests it and falls back to `$HOME/tmp/<jobid>`;
if you write your own, do the same. Nothing to do with the analysis.

**Killed, with no R error** — out of memory. Raise `mem` in the matching
`SELECT_*` and resubmit that job alone.

**Walltime exceeded** — resubmit the same job. Steps 03 and 04 cache
each completed run under `results/cache/`.

**`cannot open file 'R/00_setup.R'`** — the job did not start in the
repository. Submit from the repository root so that `$PBS_O_WORKDIR`
points at it.

**A dependent job shows `H` forever** — the job it waits on failed.
`qstat -xf <jobid> | grep Exit_status` on the earlier one, then
`qdel` the held jobs.

**No network on the login node either** — fetch the five files listed in
`R/01_download.R` by hand into `data/`, and run `R/07_enrichment.R`
from a machine that does have access, copying `results/enrichr/` back.
