# shape

RNA SHAPE analysis for tRNAs: from FASTQ files to per-base reactivity, secondary structures and plots. The scripts run on SLURM and use [RNA Framework](https://github.com/dincarnato/RNAFramework) (`rf-*`) from a Singularity image.

## Set up

1. Copy the settings file into your project folder and fill it in:

   ```bash
   cp /path/to/shape/config.example.sh /path/to/project/config.sh
   ```

2. Submit every script from that folder, so it finds `config.sh`:

   ```bash
   cd /path/to/project
   sbatch /path/to/shape/tRNA/03_fastqc.sh
   ```

To use a settings file somewhere else, add `--export=ALL,CONFIG=/path/to/config.sh`. A script stops with a message if a setting is missing.

Module names and conda environments (`umi_tools_1.1.4`, `fastx_toolkit_0.0.14`) are the Crick's, so check them before running elsewhere.

## Run order

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `merge_lanes.sh` (optional) | Joins lanes of the same sample | `merged_reads/` |
| 2 | `01_samplesheet.sh` | Lists samples: `bash 01_samplesheet.sh <fastq_dir> <output.csv>` | CSV: sample, R1, R2 |
| 3 | `concat_reads.sh` (optional) | Joins two sequencing runs and lists the result | `concat_reads/` |
| 4 | `02_preprocess_reads.sh` (array) | R1 only: trims, extracts UMIs, clips, reverse complements | `01_preprocess_reads_outs/` |
| 5 | `03_fastqc.sh` | FastQC and MultiQC | `01_preprocess_reads_outs/06_fastqc/` |
| 6 | `04a_bowtie2_index.sh` | Builds the Ala and Pro indexes. Once per reference | `REFDIR/02_bowtie2_index/` |
| 7 | `04b_bowtie2.sh` | Aligns to both tRNAs | `02_bowtie2_outs/` |
| 8 | `umidedup.sh` (array) | Removes PCR duplicates. **Run once per tRNA**, see below | `06_umi_dedup_Ala/`, `06_umi_dedup_Pro/` |
| 9 | `umigather.sh` | Summarises duplicates: `bash umigather.sh <log_dir> <output.csv>` | CSV |
| 10 | `05_rf-count.sh` | Counts mutations per base | `03_rf-count_*_outs/` |
| 11 | `07_rf-norm.sh` | Normalises DMS and 5NIA against DMSO | `04_rf-norm_*_outs/` |
| 12 | `08_rf-wiggle.sh` | Makes wiggle tracks | next to the XML files |
| 13 | `09_rf-fold.sh` | Predicts a structure for each replicate | `05_rf-fold_*_outs/` |
| 14 | `10_rftools_cov.sh` | Writes coverage tables | `03_rf-count_*_outs/` |
| 15 | `11_rf_comb_fold.sh` | Combines three replicates, then folds | `06_rf-combine_*`, `07_rf-fold_*` |

**Array jobs:** set the array to the number of samples:

```bash
sbatch --array=1-$(wc -l < samplesheet.csv) /path/to/shape/tRNA/umidedup.sh
```

**Deduplication** uses the Pro alignments unless told otherwise. For Ala, add `--export=ALL,TRNA=Ala`.

**`meta.csv`** has one row per sample: name, tRNA (`Ala`, `Pro` or `Pro_Dic`) and reagent (`DMS`, `5NIA` or `DMSO`). Each treated group needs as many samples as its DMSO group, in matching order.

## Plots

| Script | What it does | Run with |
|---|---|---|
| `shapeplotr.sh` | Reactivity, Shannon entropy and structure for each tRNA and reagent, using `shapeplotr.R`. Needs steps 12, 14 and 15 | `bash shapeplotr.sh` |
| `CovPlots.R` | Coverage and mutation plots | `Rscript CovPlots.R /path/to/project` |
| `deltaShape.R` | Difference in reactivity, Pro against Pro_Dic | `Rscript deltaShape.R /path/to/project` |

The reference tRNA sequences are the two `.fa` files in `tRNA/`.
