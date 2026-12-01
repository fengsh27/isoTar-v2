# Running isoTar 2 miR-Target predictions on OSC

This folder runs isoTar 2's **miR-Target** workflow (miRNA → predicted target genes)
for a list of miRNAs as a Slurm job array on the Ohio Supercomputer Center, using
the isoTar 2 backend image under Apptainer. No web server is involved: each array
task runs the same prediction tools and the same result parsing as the website,
and writes the same consensus table. A test run of hsa-let-7a-5p gave exactly the
website's numbers (8,842 target transcripts, 118 predicted by all four tools run).

| File | What it is |
|---|---|
| `isotar.def` | Builds the Apptainer image from isoTar 2 Docker image 0.3.41 or older |
| `predict_mirna.sh` | Predicts the targets of one miRNA (runs inside the image) |
| `run_array.sbatch` | The Slurm array job: one task per miRNA in `mirnas.txt` |
| `mirnas.txt` | Example miRNA list |
| `collect_results.py` | Combines all miRNAs' results into three tables |

Replace `PAS0000` below and in `run_array.sbatch` with your OSC project code.

## 1. Copy this folder to OSC

Put it in your project's scratch space, where the results will be written (many
files; scratch has room for them):

```bash
mkdir -p /fs/scratch/PAS0000/$USER/isotar
# copy predict_mirna.sh, run_array.sbatch, mirnas.txt, collect_results.py, isotar.def there
cd /fs/scratch/PAS0000/$USER/isotar
mkdir -p logs
```

Scratch deletes files not accessed for 60 days, so copy the results you keep to
your project space (`/fs/ess/PAS0000`) when the run is done.

## 2. Build the image (once)

The image is large (16.5 GB unpacked). Build it in an interactive job, not on a
login node, with the cache on the node's local disk, and keep the `.sif` in
project space, which is not purged:

```bash
sinteractive -n 8                       # add -A PAS0000 if asked for a project
mkdir -p /fs/ess/PAS0000/isotar
cd /fs/ess/PAS0000/isotar
export APPTAINER_CACHEDIR=$TMPDIR APPTAINER_TMPDIR=$TMPDIR
apptainer build --fakeroot isotar-v2_0.3.41.sif /fs/scratch/PAS0000/$USER/isotar/isotar.def
```

For image 0.3.41 or older, use `isotar.def`; do not `apptainer pull` it directly.
In those images the 3′ UTR references and TargetScan datasets are readable by root
only. The web server runs as root, but Apptainer runs as you, so a plain pull fails
with `Permission denied: /opt/reference_files/...`. The `.def` file makes them
readable.

Images released after 0.3.41 have this fixed and can be pulled as they are (same
`sinteractive` and `export` lines as above; replace `<version>`):

```bash
apptainer pull isotar-v2_<version>.sif docker://frankfeng78/isotar-v2:<version>
```

## 3. Check it with one quick miRNA (about 1 minute)

Still in the interactive job, from the folder of step 1:

```bash
cd /fs/scratch/PAS0000/$USER/isotar
apptainer exec --cleanenv -B "$PWD":/w /fs/ess/PAS0000/isotar/isotar-v2_0.3.41.sif \
  bash /w/predict_mirna.sh hsa-miR-21-5p hg38 /w/test/hsa-miR-21-5p 8 miRanda
cat test/hsa-miR-21-5p/status.txt          # succeeded
head -3 test/hsa-miR-21-5p/output/predictions.csv
```

`-B "$PWD":/w` mounts the folder inside the image at `/w`. Keep doing that: scratch
is not mounted into containers by default, and miRanda crashes ("stack smashing
detected") when a file path is longer than 200 characters, which a short `/w`
avoids.

## 4. Run the whole list

1. Put your miRNAs in `mirnas.txt`, one per line, as miRBase mature IDs of the
   species (`hsa-miR-21-5p`). For a custom miRNA, write a name and its mature
   sequence (17–30 nt): `my_edited_mir  UGAGGUAGUAGGUUGUGUGGUU`.
2. Edit the settings at the top of `run_array.sbatch`: `--account`, `SIF`, `GENOME`
   and `TOOLS`.
3. Submit one array task per miRNA, at most 20 running at a time:

   ```bash
   n=$(grep -cvE '^\s*(#|$)' mirnas.txt)
   sbatch --array=1-$n%20 run_array.sbatch
   squeue -u $USER                           # progress
   ```

   Each task writes its log to `logs/isotar_<jobid>_<task>.out` and its results to
   `results/<miRNA>/`.
4. If some tasks fail or hit the time limit, fix the cause and submit the same
   command again. Finished miRNAs are skipped; only the others run again.

**Choosing tools and time.** Measured genome-wide on 8 cores for one miRNA:
miRanda and TargetScan take under a minute, DMISO about 2 minutes, miRmap and PITA
4–12 minutes, and **RNAhybrid 6–50 minutes**. All six took about 1 hour for
hsa-let-7a-5p, hence `--time=03:00:00`. For a fast first pass over many miRNAs,
leave RNAhybrid out. TargetScan exists only for hg19, hg38, mmu, dme, dre and cel;
for rat, dog, macaque, chimpanzee and opossum drop it from `TOOLS`.

## 5. Combine the results

```bash
python3 collect_results.py results
```

It writes three tables into `results/` and lists any miRNA that did not succeed:

| File | One row per | Use it for |
|---|---|---|
| `run_summary.csv` | miRNA | Status, genome, precursor used, tools, target counts |
| `targets_by_transcript.csv` | miRNA × RefSeq transcript | The website's view: counts match the site |
| `targets_by_gene.csv` | miRNA × gene | Gene lists; a gene counts as predicted by a tool if any of its transcripts is |

Both target tables give `n_tools` and `tools` (which tools predict the target) and
are sorted with the best-supported targets first. One gene often has several RefSeq
transcripts, so the gene table is shorter: for hsa-let-7a-5p, 8,842 transcripts are
3,593 genes.

Per miRNA, `results/<miRNA>/output/predictions.csv` has one row per target and
tool (`gene_id` is the RefSeq transcript), and the tool folders keep each tool's
raw output and scores.

## Notes

- **Several precursors.** Some miRNAs come from more than one precursor
  (hsa-let-7a-5p has three). The first one miRBase lists is used, as on the website;
  the mature sequence, and so the prediction, is the same. `run_summary.csv`
  records which one.
- **Not covered here:** shifted or modified miRNA variants, restricting to a target
  list, miR-LncRNA, and enrichment. Use the website for those, or ask us.
- **Version.** These scripts were tested with image 0.3.41. With a newer image,
  pull it as in step 2 and change `SIF` in `run_array.sbatch`.

## Troubleshooting

| Message | Cause and fix |
|---|---|
| `Permission denied: /opt/reference_files/...` | Image 0.3.41 or older was pulled directly. Build it from `isotar.def` (step 2), or use a newer image. |
| `stack smashing detected`, or `output path too long for miRanda` | A file path is over 200 characters. Mount the folder at `/w` (`-B "$PWD":/w`). |
| `FAILED at mirna_processing (is '...' a miRBase ID of this species?)` | A typo, or a miRNA of another species than `GENOME` (`hsa-` is human, `mmu-` mouse). |
| `Targetscan has no dataset for ...` | That species has no TargetScan; remove it from `TOOLS`. |
| A task ends with `DUE TO TIME LIMIT` in its log | Raise `--time`, or leave out RNAhybrid, then resubmit; finished miRNAs are skipped. |
