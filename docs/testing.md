# Testing CLIPs4U

The test suite lives in `tests/` and is run with [pytest](https://pytest.org).

## Quick start

```bash
conda env create -n clips4u -f env.yml      # or any env with snakemake>=8, pysam, pyyaml, pytest
conda activate clips4u
pytest                   # unit + dry-run tests, ~10 s, no bioinformatics tools needed
pytest -m integration    # end-to-end runs on synthetic data, ~2 min, needs the tools from env.yml
pytest -m "integration or not integration"   # everything
```

## Test layers

| File | What it covers | Needs |
|---|---|---|
| `test_config.py` | config merging (False/0 are kept), validation of every enumerated option, aligner aliases, GENCODE release parsing, sample discovery (names, duplicates, sample sheet, directory scan, test-data fallback), config auto-detection, shell fragments (UMI, adapters, NextSeq) | Python |
| `test_genome.py` | GENCODE URLs for human and mouse (incl. GRCm38/GRCm39 switch and `basic` GTF availability), resource paths, merging of STAR/bowtie parameter strings | Python |
| `test_paralyzer_ini.py` | PARalyzer ini rendering, all signal-extension modes, COLLAPSED mode | Python |
| `test_conv_stats.py` | mismatch/conversion counting on a hand-built BAM (strand handling, deletions, duplicate/secondary reads, G>A mode, empty PARalyzer output, multi-process mode), PARalyzer 1-based coordinates, **bit-for-bit comparison with the original pysamstats implementation on random data** (`tests/legacy/add_conv_stats_v1.py`) | pysam (+ pysamstats for the legacy comparison, skipped otherwise) |
| `test_download.py` | MD5SUMS parsing, download + checksum + decompression via `file://` URLs, cleanup on checksum mismatch | Python |
| `test_workflow_dryrun.py` | the Snakemake DAG: rule selection for bowtie / STAR / repeat removal / 2nd trimming / user-supplied indexes / GENCODE download (mouse URLs), per-sample independence, one FastQC job per sample, threads, config auto-detection, clear errors for invalid config, **dry runs have no side effects**, `--lint` parses | Snakemake |
| `test_integration.py` (`-m integration`) | full runs on a synthetic PAR-CLIP dataset with bowtie and with STAR, with repeat removal against the bundled human repeat index, and the complete workflow incl. R annotation, bigWigs, MEME and the HTML report (BED coordinates checked against the genome): all planted binding sites recovered on the correct strand, PARalyzer coordinates validated against the genome, conversion statistics, logs needed by the report, temporary files removed, **re-running is a no-op**, references reused by another project | tools from `env.yml`; each test is skipped if its tools/R packages are missing |

## Synthetic data

`tests/make_synthetic_project.py` builds a small project (two chromosomes of 20 kb and 15 kb, a GTF,
and two FASTQ files with binding sites on both strands, T>C conversions, background reads and a 3' adapter).
It can be used on its own to try the workflow:

```bash
python tests/make_synthetic_project.py /tmp/clips4u_demo
cd /tmp/clips4u_demo
snakemake --snakefile /path/to/CLIPs4U/workflow/Snakefile --directory work --configfile config.yaml --cores 4
```

## Not yet covered

* The R steps are only covered end-to-end (no unit tests).
* The legacy-comparison test needs `pysamstats` (`conda install -c bioconda pysamstats`), which is not part of
  `env.yml`; it is skipped otherwise.
* No CI is configured yet (planned: GitHub Actions running `pytest` and `pytest -m integration`).
