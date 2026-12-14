# DataPreparing

This Python package prepares mtDNA samples and analyzes paired energy measurements from [MitoFragilityScore](https://github.com/NathanFiorellino/MitoFragilityScore). The [parent workflow](https://github.com/olegpecheneg/mitofragility_pipeline) provides the Dockerfile and SLURM script. Use matching revisions of both repositories.

## Local setup

Run these commands from DataPreparing on Linux AMD64 with Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r requirements.txt
python run_pipeline.py --help
```

## Generate individual FASTA files

```bash
python run_pipeline.py generate --csv snv_csv/snvs.csv --output ../samples --region Short_Test
```

The CSV contains position, ref_allele and alt_allele. Positions are one-based. The generator deduplicates substitutions, checks reference alleles and writes one FASTA per matching change. Inspect generation.csv in the new output folder. Choose Full to include the entire reference.

For Excel, replace the CSV argument with `--excel PATH --fdr THRESHOLD`. The reader matches Allele1 and Allele2 against rCRS at Position and filters the supplied FDR. Select a suitable threshold explicitly. Optional Excel filters are `--trait` and `--positions`. The options `--interval chrM:1000-2000` and `--exclude-snps '1555A>G'` work with either source. Use --synonymous-only for conservative coding SNVs on NC_012920.1 with mitochondrial table 2, both frames in overlaps and the reverse strand of ND6. Start codons, terminal stops and noncoding positions are excluded. See generation.csv.

## Run and inspect

```bash
python run_pipeline.py full --input ../samples --region Short_Test
python run_pipeline.py report ../results/RUN_ID
python run_pipeline.py analyze ../results/RUN_ID/report --summary-only
```

Full requires the parent checkout. Report rebuilds HTML, CSV, PNG, TXT and JSON from a completed engine run. It does not update an existing archive. Open report/index.html. Each scatter point links to the construct's measurements. For CLI sequence searches run `python -m dataprep.runner PATH_TO_SEQUENCE_SEARCH_CSV QUERY`.

Both full and report include the cohort dashboard and eligible group plots automatically. Open report/_cohort/index.html to inspect distributions for all paired constructs and equally weighted sample means. The summary and group effect plots use ALT minus REF. Current individual diff and outlier files also use ALT minus REF. Regenerate old files before comparing. The Manhattan panels show ALT minus REF, signed robust Z and ALT rank minus REF rank. The two-sided dashboard under report/_cohort/robust includes all samples even when Z is undefined.

To change thresholds for a separate exploratory analysis, use python -m dataprep.run_all_analysis --help. The integrated group step uses Wilcoxon and FDR 0.05. A panel must have one substitution per sample at distinct positions. If eligibility checks fail, the cohort dashboard explains the reason.
