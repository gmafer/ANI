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

The scripts are designed for the MARBITS SLURM cluster and include MARBITS-specific paths, modules, and account settings. Curated SAGs are the default input source for options 1 and 2, but option 3 also supports independent nucleotide genome FASTAs from any readable directory on the cluster. External-only projects do not require access to the curated SAGs tree.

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
│   ├── good_sorting_ANI_tables.sh
│   └── ani_common.sh
├── lists/                       # Created by stage 0.1
└── data/                        # Created by stage 0.1
    ├── clean/
    └── logs/
```

Run the workflow from the project root unless stated otherwise.



## MARBITS-specific data locations

The preparation scripts use the following curated data tree:

```text
/mnt/cold02/bio/massanalab2/02-PROCESSED_DATA/SAGs_curated/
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

These paths are used only for curated SAGs (options 1 and 2). For external genomes, use option 3 instead; no curated-path edits are needed. Running outside MARBITS may still require adapting SLURM settings and software modules.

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

Blank lines and full-line comments are ignored. IDs must be unique within a group and cannot contain the reserved separator `_to_`. Array jobs select only `*_lists.txt` files in deterministic order. Groups can contain any number of individuals >= 2. For N individuals, each mer produces N² BLAST comparisons including N self-comparisons, and N(N-1) directional non-self histogram panels. Runtime and figure width grow quadratically.

## Running the workflow

### 1. Build the comparison lists

Clone the repository into a new project and run the interactive list builder. It automatically creates `lists/`, `data/clean/` and `data/logs/`, preserving existing contents.

```bash
git clone https://github.com/gmafer/ANI.git ANI_myproject
cd ANI_myproject
```

Run:

```bash
bash scripts/0.1-build_lists.sh
```

[`0.1-build_lists.sh`](scripts/0.1-build_lists.sh) offers three ways to define comparisons:

- Import an existing CoSAG by entering its numeric ICM identifier.
- Create a custom group of curated SAGs by entering a name and a list of sample identifiers.
- Import external genomes by entering the full path of a folder containing nucleotide FASTA files.
- Finish (option 4) to update SLURM array sizes.

For an existing CoSAG, the script searches `SAGs_FINAL_GENOMES` and imports the corresponding `*_made_with_*.txt` file.

The script creates files under `lists/` and automatically changes the `#SBATCH --array` ranges in the two SLURM scripts to match the number of comparison groups.

The array ranges can also be updated without opening the interactive menu:

```bash
bash scripts/0.1-build_lists.sh --sync-arrays
```

#### Option 3: external genomes from a folder

Use this option to compare personal genomes or assemblies outside the curated SAGs environment. Each folder represents one comparison group and must contain at least two nucleotide FASTAs (one assembly per file).

**Before running option 3, put all personal genomes you want to compare in a single folder.** Include only the genomes you want to compare: all supported FASTA files directly inside that folder will be imported, but subdirectories will not be searched.

For example:

```text
/home/gmarimon/personal_genomes/
├── genome_A.fasta
├── genome_B.fna
└── genome_C.fa.gz
```

Select option 3, enter the folder path, then choose a comparison name (the folder basename is suggested). The script finds all supported files directly inside the folder (not recursively), derives sample IDs by stripping the FASTA and optional gzip extensions, validates their records and IUPAC nucleotide symbols, prints the detected files and comparison counts, and requests confirmation before importing.

Accepted extensions, case-insensitively: `.fasta`, `.fa`, `.fna`, and their `.gz` variants. Unrelated extensions (including `.faa`) are ignored. Use nucleotide assemblies, not protein sequences; alphabet validation cannot establish biological provenance. Invalid or duplicate sample IDs, duplicate source files, malformed FASTAs and groups with fewer than two genomes are rejected. File names must yield valid sample IDs. Absolute paths, project-relative paths and paths beginning with `~/` are accepted; spaces in the folder path are supported.

The two generated files are:

```text
lists/personal_genomes_lists.txt
lists/personal_genomes_sources.tsv
```

The list contains one sample ID per line, as for curated groups. The headerless TSV contains exactly one sample ID and absolute source path per line, separated by a tab. Only `*_lists.txt` files count toward SLURM arrays; manifests do not count as additional groups.

Repeat option 3 for additional folders. Curated and external groups can coexist in a project. A folder import represents one external-only group; it does not automatically mix curated IDs with external genomes within a group.

### 2. Locate and stage the scaffold FASTAs

Run:

```bash
bash scripts/0.2-needed_scaffolds.sh
```

[`0.2-needed_scaffolds.sh`](scripts/0.2-needed_scaffolds.sh) resolves every identifier in the comparison lists and searches for filtered scaffold files using this priority:

1. `*_filter3_scaffolds_clean_hdr.fasta`
2. `*_filter3_scaffolds.fasta`
3. `*_filter3_scaffolds_hdr.fasta`

For an external group, stage 0.2 instead reads its `<group-name>_sources.tsv` manifest, verifies that every listed sample has exactly one source, validates the FASTAs again and copies or decompresses them. It does not search the curated SAGs tree for external IDs. The source files remain untouched.

The selected FASTAs are copied to:

```text
data/clean/scaffolds_needed/<group-name>_scaffolds/
```

Each staged file is given a normalized name:

```text
<sample>_filter3_scaffolds.fasta
```

For external assemblies, the `_filter3_scaffolds.fasta` suffix is for compatibility only: no filter3 decontamination is performed by this workflow. The usual minimum query scaffold length (1,000 bp), fragment sizes, BLAST settings, ANI and AF calculations still apply. The target database is built from the full staged assembly.

A group is skipped if:

- A sample cannot be found.
- More than one possible FASTA is found.
- The same source FASTA is assigned to multiple samples.
- The list contains duplicate or invalid sample identifiers.
- Unexpected FASTA files already exist in the destination directory.

For curated groups, additional scaffold directories can be supplied as a colon-separated environment variable:

```bash
ANI_EXTRA_SCAFFOLDS=/path/to/first:/path/to/second \
    bash scripts/0.2-needed_scaffolds.sh
```

Once all groups are ready, this stage synchronizes the SLURM array ranges again.

### 3. Prepare the query fragments and BLAST databases

Stage 0.1 has already created `data/logs/`, which SLURM needs before opening job output files. No manual directory creation is necessary.

Submit the first SLURM array:

```bash
sbatch scripts/1-ANI_DB_prep_150_250_500_1000.sh
```

[`1-ANI_DB_prep_150_250_500_1000.sh`](scripts/1-ANI_DB_prep_150_250_500_1000.sh):

- Assigns one comparison group to each SLURM array task.
- Removes scaffolds shorter than 1,000 bp using SeqKit.
- Splits the retained sequences into 150, 250, 500, and 1,000 bp fragments using `pyfasta`.
- Creates one nucleotide BLAST database per sample within the group, preventing concurrent writes when groups share samples.

Generated query files are stored under:

```text
data/clean/temp_<group-name>/
```

BLAST databases are stored under:

```text
data/clean/blastdb/<group-name>/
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

Missing result files or individual comparison lines are represented by `NA` values. Query and target are matched by exact file names rather than line position.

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

Self-comparisons are set to `100` only when the self-aligned length is positive. Missing values and zero denominators produce `NA`. Rows are queries; columns are targets.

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

Self-comparisons are excluded using exact sample IDs. One JPG per comparison group contains four rows (150, 250, 500, and 1K mer), with one column per directional non-self comparison, consistent across rows. The x-axis covers 70–100% identity; the y-axis is shared within each mer row and can differ across rows. Missing files and no-hit comparisons retain their own labeled panels. Very large groups produce wide images, with raster DPI reduced to limit image dimensions.

```text
blast_distributions_combined_jpg_<project>/
├── <group-1>.jpg
└── <group-2>.jpg
```

The script also creates:

```text
histogram_data_<project>.tsv
histogram_comparison_status_<project>.tsv
```

This table reports the number and estimated megabases of hits in the following identity intervals:

- `(99, 100]`
- `(98, 99]`
- `(97, 98]`
- `(96, 97]`

The combined `Size 100-97` column gives the nominal fragment megabases represented by these four intervals (not unique aligned genome coverage). The group-level table pools directional non-self hits; incomplete groups have NA summary values. The status table records every expected directional comparison, distinguishing missing/malformed files from valid zero-hit results.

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
├── histogram_comparison_status_<project>.tsv
└── blast_distributions_combined_jpg_<project>/
```

## Script reference

| Script | Purpose |
|---|---|
| [`0.1-build_lists.sh`](scripts/0.1-build_lists.sh) | Creates curated or external comparison lists and source manifests; synchronizes SLURM arrays. |
| [`0.2-needed_scaffolds.sh`](scripts/0.2-needed_scaffolds.sh) | Resolves curated FASTAs or validates and stages external genome FASTAs. |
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
| [`ani_common.sh`](scripts/ani_common.sh) | Shared list, manifest, FASTA validation and array-selection helpers. |

## Updating an existing run

To regenerate only plots from existing BLAST results, run `Rscript scripts/7-new_histograms_ANI_review.R PROJECT` followed by `bash scripts/8-collect_outputs.sh PROJECT`. Stage 8 moves any previous collected per-mer directory into a uniquely named `legacy_histograms_PROJECT.*` backup in the project root. To rerun BLAST with the group-specific database layout, rerun stage 1 before stage 2. Existing raw BLAST and summary formats remain compatible.

## Important behavior when rerunning

Several stages deliberately replace previous results:

- Stage 1 deletes `data/clean/temp_<group-name>/`.
- Stage 2 deletes the raw BLAST and ANI-result directories for each group and fragment size.
- Stage 3 deletes `ANI_tables_temp` and `ANI_tables_sorted`.
- Stages 4–6 truncate and recreate their combined output files.

Back up any results that must be retained before rerunning these stages.

The scaffold-staging stage is more conservative: it refuses to modify a comparison directory if unexpected FASTA files are present.
