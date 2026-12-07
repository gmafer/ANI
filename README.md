# Reduced-fragment ANI workflow

This repository contains a MARBITS-oriented workflow for comparing groups of SAGs or genomes using BLAST-based Average Nucleotide Identity (ANI).

The workflow:

1. Defines groups of samples to compare.
2. Locates and stages their filtered scaffold FASTA files.
3. Splits scaffolds into 150, 250, 500, and 1,000 bp query fragments.
4. Builds nucleotide BLAST databases.
5. Performs all-versus-all BLAST comparisons within each group.
6. Calculates ANI and aligned-length matrices.
7. Derives directional Alignment Fraction (AF) matrices.
8. Produces combined reports, similarity histograms, and summary tables.

The scripts are designed for the MARBITS SLURM cluster and include MARBITS-specific paths, modules, and account settings.

## Repository layout

Place this README and the complete `scripts` directory at the repository root:

```text
project/
├── README.md
├── scripts/
│   ├── 0.1-build_lists.sh
│   ├── 0.2-needed_scaffolds.sh
│   ├── 1-ANI_DB_prep_150_250_500_1000.sh
│   ├── 2-reduced_ANI_blast_fast_launcher.sh
│   ├── 3-use_parser_and_sorter.sh
│   ├── 3.0-run_3_4_5_6_7_8.sh
│   ├── 4-cat_all_together.sh
│   ├── 5-make_AF_from_ANI_length.sh
│   ├── 6-full_report.sh
│   ├── 7-new_histograms_ANI_review.R
│   ├── 8-collect_outputs.sh
│   ├── ANI_results_parser.sh
│   └── good_sorting_ANI_tables.sh
├── lists/                       # Created by stage 0.1
└── data/                        # Created while running the workflow
```

Run the workflow from the project root unless stated otherwise.

## Requirements

### MARBITS and SLURM

The two computational stages are SLURM array jobs configured with:

- SLURM account: `emm2`
- Eight CPUs per task
- MARBITS environment modules
- Log files under `data/logs/`

The scripts load the following modules:

```bash
module load blast
module load python/3.8.5
module load seqkit
```

### Command-line software

The workflow requires:

- Bash
- SLURM
- NCBI BLAST+ (`makeblastdb` and `blastn`)
- SeqKit
- Python 3
- `pyfasta`, including its `pyfasta split` command
- GNU `awk`—the table sorter uses `asort()`
- Standard Unix tools including `find`, `grep`, `sed`, `paste`, and `coreutils`
- R
- The R package collection `tidyverse`

The post-processing wrapper currently reminds the user to activate:

```bash
conda activate R-4.5.1
```

Any R environment containing `tidyverse` can be used.

## MARBITS-specific data locations

The preparation scripts use the following curated data tree:

```text
/mnt/smart/scratch/emm2/02-PROCESSED_DATA/SAGs_curated/
```

The configured locations include:

```text
SAGs_FINAL_GENOMES/
SAGs_INDIVIDUAL/BL_SAGS_180508/75_david/
SAGs_INDIVIDUAL/BL_SAGS_200915/227_Alacant/
SAGs_INDIVIDUAL/BL_SAGS_200915/31_Leuven/
```

The scaffold resolver recognizes sample identifiers beginning with:

- `ICM` for final genomes or CoSAGs
- `A` for David SAGs
- `P` for Alacant SAGs
- `GC` for Leuven SAGs

For translated David SAG identifiers, it optionally uses:

```text
$HOME/david_translation_SAGs_2018.txt
```

These paths must be edited in the preparation scripts if the workflow is used outside the current MARBITS data organization.

## Comparison-list format

Every comparison group is represented by:

```text
lists/<group-name>_lists.txt
```

Each file must contain one sample identifier per line:

```text
ICM0003
ICM0024
ICM0026
```

Use at least two different samples per comparison.

Sample names may contain letters, numbers, underscores, dots, and hyphens. They must begin with a letter or number.

Do not add comments or other files to `lists/`. Although some preparation code can ignore comment lines, the SLURM scripts treat every non-empty line as a sample identifier and select array groups using the complete output of `ls lists/`.

## Running the workflow

### 1. Build the comparison lists

Run the interactive list builder:

```bash
bash scripts/0.1-build_lists.sh
```

[`0.1-build_lists.sh`](scripts/0.1-build_lists.sh) offers two ways to define comparisons:

- Import an existing CoSAG by entering its numeric ICM identifier.
- Create a custom group by entering a name and a list of sample identifiers.

For an existing CoSAG, the script searches `SAGs_FINAL_GENOMES` and imports the corresponding `*_made_with_*.txt` file.

The script creates files under `lists/` and automatically changes the `#SBATCH --array` ranges in the two SLURM scripts to match the number of comparison groups.

The array ranges can also be updated without opening the interactive menu:

```bash
bash scripts/0.1-build_lists.sh --sync-arrays
```

### 2. Locate and stage the scaffold FASTAs

Run:

```bash
bash scripts/0.2-needed_scaffolds.sh
```

[`0.2-needed_scaffolds.sh`](scripts/0.2-needed_scaffolds.sh) resolves every identifier in the comparison lists and searches for filtered scaffold files using this priority:

1. `*_filter3_scaffolds_clean_hdr.fasta`
2. `*_filter3_scaffolds.fasta`
3. `*_filter3_scaffolds_hdr.fasta`

The selected FASTAs are copied to:

```text
data/clean/scaffolds_needed/<group-name>_scaffolds/
```

Each staged file is given a normalized name:

```text
<sample>_filter3_scaffolds.fasta
```

A group is skipped if:

- A sample cannot be found.
- More than one possible FASTA is found.
- The same source FASTA is assigned to multiple samples.
- The list contains duplicate or invalid sample identifiers.
- Unexpected FASTA files already exist in the destination directory.

Additional scaffold directories can be supplied as a colon-separated environment variable:

```bash
ANI_EXTRA_SCAFFOLDS=/path/to/first:/path/to/second \
    bash scripts/0.2-needed_scaffolds.sh
```

Once all groups are ready, this stage synchronizes the SLURM array ranges again.

### 3. Prepare the query fragments and BLAST databases

Create the log directory before submitting the job. SLURM opens output files before executing the script itself.

```bash
mkdir -p data/logs
```

Submit the first SLURM array:

```bash
sbatch scripts/1-ANI_DB_prep_150_250_500_1000.sh
```

[`1-ANI_DB_prep_150_250_500_1000.sh`](scripts/1-ANI_DB_prep_150_250_500_1000.sh):

- Assigns one comparison group to each SLURM array task.
- Removes scaffolds shorter than 1,000 bp using SeqKit.
- Splits the retained sequences into 150, 250, 500, and 1,000 bp fragments using `pyfasta`.
- Creates one nucleotide BLAST database per sample.

Generated query files are stored under:

```text
data/clean/temp_<group-name>/
```

BLAST databases are stored under:

```text
data/clean/blastdb/
```

The script expects `pyfasta` to generate names such as:

```text
<sample>_min1kb.split.150mer.fasta
<sample>_min1kb.split.250mer.fasta
<sample>_min1kb.split.500mer.fasta
<sample>_min1kb.split.1Kmer.fasta
```

### 4. Run the all-versus-all ANI comparisons

After every task in stage 1 finishes successfully, submit:

```bash
sbatch scripts/2-reduced_ANI_blast_fast_launcher.sh
```

[`2-reduced_ANI_blast_fast_launcher.sh`](scripts/2-reduced_ANI_blast_fast_launcher.sh) compares every query sample against every target sample within the same group.

The BLAST configuration includes:

- `blastn`
- 50% minimum query coverage per HSP
- One HSP per target
- One target sequence per query
- E-value threshold of `1e-5`
- Eight threads by default

The minimum retained alignment length is half of the query-fragment length:

| Fragment size | Minimum alignment |
|---:|---:|
| 150 bp | 75 bp |
| 250 bp | 125 bp |
| 500 bp | 250 bp |
| 1,000 bp | 500 bp |

Raw BLAST results are written to:

```text
data/clean/reduced_blast_1to1s/<fragment-size>mer/<group-name>/
```

Per-target ANI summaries are written to:

```text
data/clean/ANI_results_50/<fragment-size>mer/<group-name>_ANI_results/
```

For each query-to-target comparison:

- Aligned length is the sum of retained alignment lengths.
- ANI is the alignment-length-weighted mean percentage identity.
- Comparisons without retained alignments receive `NA` for ANI.

Stages 1 and 2 can be submitted with a SLURM dependency:

```bash
JOB_ID=$(sbatch --parsable scripts/1-ANI_DB_prep_150_250_500_1000.sh)

sbatch --dependency="afterok:${JOB_ID}" \
    scripts/2-reduced_ANI_blast_fast_launcher.sh
```

### 5. Generate tables, reports, and plots

Wait for the complete stage 2 array to finish. Then activate the R environment and run:

```bash
conda activate R-4.5.1
bash scripts/3.0-run_3_4_5_6_7_8.sh
```

[`3.0-run_3_4_5_6_7_8.sh`](scripts/3.0-run_3_4_5_6_7_8.sh) runs stages 3–8 in order.

The wrapper derives the project name from the current directory and removes an initial `ANI_`. For example:

```text
ANI_test → test
```

It asks for confirmation before starting, allowing the project name to be changed.

## Post-processing stages

### Stage 3: build and sort ANI matrices

[`3-use_parser_and_sorter.sh`](scripts/3-use_parser_and_sorter.sh) processes all four fragment sizes.

For every group, it calls:

- [`ANI_results_parser.sh`](scripts/ANI_results_parser.sh), which converts the per-target summaries into ANI percentage and aligned-length matrices.
- [`good_sorting_ANI_tables.sh`](scripts/good_sorting_ANI_tables.sh), which alphabetically sorts both matrix dimensions.

Missing result files are represented by `NA` values.

Outputs are written to:

```text
data/clean/ANI_tables_temp/
data/clean/ANI_tables_sorted/
```

Stage 3 deletes and recreates both directories whenever it runs.

### Stage 4: concatenate ANI matrices

[`4-cat_all_together.sh`](scripts/4-cat_all_together.sh) concatenates the sorted group matrices into project-level files for every fragment size:

```text
data/clean/ANI_percentage_combined_<project>_<size>mer.tsv
data/clean/ANI_length_combined_<project>_<size>mer.tsv
```

### Stage 5: calculate Alignment Fraction

[`5-make_AF_from_ANI_length.sh`](scripts/5-make_AF_from_ANI_length.sh) calculates a directional AF matrix for every group.

For a query sample and target sample:

```text
AF (%) = aligned length against target / self-aligned diagonal length × 100
```

Self-comparisons are set to `100`. Missing values and zero denominators produce `NA`.

Per-group AF matrices are saved alongside the sorted ANI matrices. Combined AF tables are written to:

```text
data/clean/AF_combined_<project>_<size>mer.tsv
```

### Stage 6: generate complete reports

[`6-full_report.sh`](scripts/6-full_report.sh) combines the following sections for every group:

- ANI percentage
- ANI aligned length
- AF alignment fraction

A report is generated for each fragment size:

```text
ALL_50_<project>_150mer_ANI_AF_combined.tsv
ALL_50_<project>_250mer_ANI_AF_combined.tsv
ALL_50_<project>_500mer_ANI_AF_combined.tsv
ALL_50_<project>_1Kmer_ANI_AF_combined.tsv
```

Copies are placed in the project root. Additional copies remain under the corresponding `data/clean/ANI_tables_sorted/<size>mer/` directories.

### Stage 7: generate histograms and histogram summaries

[`7-new_histograms_ANI_review.R`](scripts/7-new_histograms_ANI_review.R) reads the raw pairwise BLAST files and generates faceted similarity histograms.

Self-comparisons are excluded from the plotted data. The plots cover the 70–100% identity interval and are written to:

```text
blast_distributions_jpg_<project>/
├── 150mer/
├── 250mer/
├── 500mer/
└── 1Kmer/
```

The script also creates:

```text
histogram_data_<project>.tsv
```

This table reports the number and estimated megabases of hits in the following identity intervals:

- `(99, 100]`
- `(98, 99]`
- `(97, 98]`
- `(96, 97]`

The combined `Size 100-97` column gives the total megabases represented by these four intervals.

### Stage 8: collect the final outputs

[`8-collect_outputs.sh`](scripts/8-collect_outputs.sh) gathers the final reports, histogram table, and histogram directory into:

```text
outputs_ANI_<project>/
```

A typical final directory contains:

```text
outputs_ANI_<project>/
├── ALL_50_<project>_150mer_ANI_AF_combined.tsv
├── ALL_50_<project>_250mer_ANI_AF_combined.tsv
├── ALL_50_<project>_500mer_ANI_AF_combined.tsv
├── ALL_50_<project>_1Kmer_ANI_AF_combined.tsv
├── histogram_data_<project>.tsv
└── blast_distributions_jpg_<project>/
```

## Script reference

| Script | Purpose |
|---|---|
| [`0.1-build_lists.sh`](scripts/0.1-build_lists.sh) | Interactively creates comparison lists and synchronizes the SLURM array ranges. |
| [`0.2-needed_scaffolds.sh`](scripts/0.2-needed_scaffolds.sh) | Locates, validates, and stages the required filter3 scaffold FASTAs. |
| [`1-ANI_DB_prep_150_250_500_1000.sh`](scripts/1-ANI_DB_prep_150_250_500_1000.sh) | SLURM array that filters scaffolds, creates query fragments, and builds BLAST databases. |
| [`2-reduced_ANI_blast_fast_launcher.sh`](scripts/2-reduced_ANI_blast_fast_launcher.sh) | SLURM array that performs all-versus-all BLAST comparisons and calculates ANI summaries. |
| [`3.0-run_3_4_5_6_7_8.sh`](scripts/3.0-run_3_4_5_6_7_8.sh) | Interactive wrapper that runs all post-processing stages. |
| [`3-use_parser_and_sorter.sh`](scripts/3-use_parser_and_sorter.sh) | Builds and sorts ANI percentage and aligned-length matrices. |
| [`ANI_results_parser.sh`](scripts/ANI_results_parser.sh) | Converts per-target ANI summaries into group matrices. |
| [`good_sorting_ANI_tables.sh`](scripts/good_sorting_ANI_tables.sh) | Alphabetically sorts the rows and columns of ANI matrices. |
| [`4-cat_all_together.sh`](scripts/4-cat_all_together.sh) | Concatenates sorted ANI matrices across groups. |
| [`5-make_AF_from_ANI_length.sh`](scripts/5-make_AF_from_ANI_length.sh) | Calculates per-group and combined directional AF matrices. |
| [`6-full_report.sh`](scripts/6-full_report.sh) | Combines ANI percentage, aligned length, and AF matrices into complete reports. |
| [`7-new_histograms_ANI_review.R`](scripts/7-new_histograms_ANI_review.R) | Generates pairwise identity histograms and the histogram summary table. |
| [`8-collect_outputs.sh`](scripts/8-collect_outputs.sh) | Collects the final reports and plots into a single output directory. |

## Important behavior when rerunning

Several stages deliberately replace previous results:

- Stage 1 deletes `data/clean/temp_<group-name>/`.
- Stage 2 deletes the raw BLAST and ANI-result directories for each group and fragment size.
- Stage 3 deletes `ANI_tables_temp` and `ANI_tables_sorted`.
- Stages 4–6 truncate and recreate their combined output files.

Back up any results that must be retained before rerunning these stages.

The scaffold-staging stage is more conservative: it refuses to modify a comparison directory if unexpected FASTA files are present.
