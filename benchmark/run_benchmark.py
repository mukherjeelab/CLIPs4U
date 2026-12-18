#!/usr/bin/env python
"""Phase 6 benchmark driver: one PAR-CLIP dataset at a time, every peak caller, resources logged.

    python benchmark/run_benchmark.py <step> <dataset_id> [options]      (env: clips4u-bench)

Steps (``all`` = fetch, detect, subsample, run, clean):
  fetch      every run as SRA object from the NCBI S3 bucket, decoded with sracha (fallback: ENA FASTQ,
             md5-checked); paired-end: the sense mate only (manifest); spot counts checked; pooled per GEO
             sample (runs of one GSM = one replicate) into raw/<sample>.fq.gz
  detect     adapter / barcode / UMI profile per sample (detect/<sample>.txt; without a download the first
             --probe reads of the sample's first run are streamed from ENA); settings stay manual
             (benchmark/datasets/dataset_settings.tsv; a dataset runs only with status "ready")
  subsample  samples with more than --deep reads also get raw/<sample>.sub<N>M.fq.gz (--sub reads)
  run        per variant (full; sub<N>M for the deep samples):
               clips4u      one Snakemake run, peak_caller both (PARalyzer, PCLIPtools port, consensus)
               pcliptools   upstream PCLIPtools (pcliptools-align: cutadapt + STAR; pcliptools-cluster)
               wavclusterr  on the CLIPs4U alignments, collapsed reads expanded
               clipper      same expanded BAM; GFF restricted to genes with >= --clipper-min-reads reads
                            (default 10); full-depth variant only unless --clipper-all-variants
             standardised BED6 in <variant>/calls/<caller>/<sample>.bed
  clean      delete raw FASTQ, expanded BAM, Snakemake intermediates (tables, cluster BEDs, PARalyzer /
             PCLIPtools utilized BAMs, upstream PCLIPtools STAR BAM and logs kept)

Every command is timed with GNU time (wall clock, max RSS) into <dataset>/resources.tsv together with the
disk use of the benchmark directory afterwards. Before downloads and runs the total use of --runs-root is
checked against --budget-gb (Phase 6 decision: 200 GB); the driver stops before exceeding it.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DS_DIR = os.path.join(REPO, "benchmark", "datasets")
CONDA = os.path.expanduser("~/miniconda3/bin/conda")
RES = os.path.join(REPO, "resources", "GRCh38_gencode_50")
EXT = os.path.join(RES, "ext_all_none")  # CLIPs4U default extended reference (no masking)
UPSTREAM = "/DATA/CLIPs4U_runs/tools/pcliptools"
CLIPPER_DATA = os.path.expanduser(
    "~/miniconda3/envs/clips4u-clipper/lib/python3.7/site-packages/clipper/data")
CLIPPER_SPECIES = "GRCh38_v40"
CALLERS = ["clips4u", "pcliptools", "wavclusterr", "clipper"]
# wavClusteR loads the whole BAM in R and forks one worker per core; every worker grows to about the parent's size
# (HNRNPK, 155 MB expanded BAM: ~11.4 GB per R process). Fixed 8 then 4 workers exhausted 62 GB RAM (OOM crash
# 2026-12-16), so the worker count is set from the BAM size and the memory available at launch.
WAVCLUSTERR_MAX_WORKERS = 4
WAVCLUSTERR_GB_PER_BAM_GB = 80   # R process size / expanded BAM size (measured ~74 on HNRNPK)
WAVCLUSTERR_MEM_SHARE = 0.75     # share of MemAvailable all R processes may use together


def snakemake_mem_mb(share=0.7):
    """Memory snakemake may hand to jobs that declare mem_mb (PARalyzer: Java heap + 1 GB)."""
    with open("/proc/meminfo") as fh:
        avail = next(int(l.split()[1]) for l in fh if l.startswith("MemAvailable")) / 1024
    return int(avail * share)


def wavclusterr_workers(bam, threads):
    """Workers so that (workers + parent) * estimated process size fits in the available memory."""
    with open("/proc/meminfo") as fh:
        avail = next(int(l.split()[1]) for l in fh if l.startswith("MemAvailable")) / 1048576
    per_proc = max(1.0, os.path.getsize(bam) / 1024 ** 3 * WAVCLUSTERR_GB_PER_BAM_GB)
    n = int(avail * WAVCLUSTERR_MEM_SHARE / per_proc) - 1
    if n < 1:
        raise RuntimeError(f"wavClusteR needs ~{2 * per_proc:.0f} GB for one worker, {avail:.0f} GB available")
    return min(threads, WAVCLUSTERR_MAX_WORKERS, n)


# ----------------------------------------------------------------------------- helpers
def log(msg, ds_dir=None):
    line = f"{time.strftime('%F %T')} {msg}"
    print(line, flush=True)
    if ds_dir:
        with open(os.path.join(ds_dir, "driver.log"), "a") as fh:
            fh.write(line + "\n")


def du_bytes(path):
    out = subprocess.run(["du", "-sb", path], capture_output=True, text=True).stdout.split()
    return int(out[0]) if out else 0


def check_disk(args, extra=0, what=""):
    used = du_bytes(args.runs_root)
    if used + extra > args.budget_gb * 1e9:
        sys.exit(f"DISK BUDGET: {args.runs_root} uses {used / 1e9:.1f} GB, {what} needs ~{extra / 1e9:.1f} GB "
                 f"more; budget {args.budget_gb} GB. Stopping.")
    return used


def run(cmd, logfile, rec, env=None, cwd=None, check=True):
    """Run a shell command under GNU time; append a resources.tsv record."""
    tfile = logfile + ".time"
    full = cmd if env is None else f"{CONDA} run --no-capture-output -n {env} bash -c {sh_quote(cmd)}"
    t0 = time.time()
    with open(logfile, "a") as fh:
        fh.write(f"\n### {time.strftime('%F %T')} {cmd}\n")
        fh.flush()
        p = subprocess.run(["/usr/bin/time", "-f", "%e\t%M", "-o", tfile, "bash", "-c", full],
                           stdout=fh, stderr=subprocess.STDOUT, cwd=cwd)
    try:
        wall, rss = open(tfile).read().strip().splitlines()[-1].split("\t")
    except (OSError, ValueError, IndexError):
        wall, rss = f"{time.time() - t0:.1f}", "NA"
    rec_row = dict(rec, wall_s=wall, max_rss_gb=f"{int(rss) / 1048576:.2f}" if rss != "NA" else "NA",
                   exit=p.returncode, disk_gb=f"{du_bytes(rec['_root']) / 1e9:.2f}",
                   time=time.strftime("%F %T"))
    write_resources(rec_row)
    if check and p.returncode != 0:
        raise RuntimeError(f"failed ({p.returncode}): {cmd} -- see {logfile}")
    return p.returncode


def sh_quote(s):
    return "'" + s.replace("'", "'\"'\"'") + "'"


RES_COLS = ["time", "dataset", "variant", "sample", "caller", "step", "wall_s", "max_rss_gb", "exit", "disk_gb"]


def write_resources(row):
    path = os.path.join(row["_ds_dir"], "resources.tsv")
    new = not os.path.exists(path)
    with open(path, "a") as fh:
        if new:
            fh.write("\t".join(RES_COLS) + "\n")
        fh.write("\t".join(str(row.get(c, "")) for c in RES_COLS) + "\n")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ----------------------------------------------------------------------------- dataset model
def load_dataset(ds_id):
    runs = [r for r in read_tsv(os.path.join(DS_DIR, "parclip_manifest.tsv")) if r["dataset_id"] == ds_id]
    if not runs:
        sys.exit(f"unknown dataset {ds_id}")
    settings = {r["dataset_id"]: r for r in read_tsv(os.path.join(DS_DIR, "dataset_settings.tsv"))}[ds_id]
    samples = {}
    for r in runs:
        sid = r["gsm"] if r["gsm"] not in ("", "NA") else r["srr"]
        s = samples.setdefault(sid, {"sample": sid, "runs": [], "reads": 0, "role": r["condition/role"],
                                     "replicate": r["replicate"], "rbp": r["rbp"], "layout": r["layout"],
                                     "sense_read": r["sense_read"]})
        s["runs"].append(r["srr"])
        s.setdefault("run_reads", {})[r["srr"]] = int(r["read_count"] or 0)
        s["reads"] += int(r["read_count"] or 0)
    return runs, settings, samples


def sense_mate(sample):
    if sample["layout"] != "PAIRED":
        return None
    txt = sample["sense_read"]
    if "R1 sense" in txt:
        return 1
    if "R2 sense" in txt:
        return 2
    sys.exit(f"{sample['sample']}: paired-end without a sense-read decision in the manifest")


def ena_files(srr):
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&fields=fastq_ftp,fastq_md5,"
           f"fastq_bytes&format=tsv&accession={srr}")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                rows = list(csv.DictReader(fh.read().decode().splitlines(), delimiter="\t"))
            break
        except OSError:
            time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(f"ENA filereport failed for {srr}")
    r = rows[0]
    return list(zip(r["fastq_ftp"].split(";"), r["fastq_md5"].split(";"), map(int, r["fastq_bytes"].split(";"))))


def pick_file(files, srr, mate):
    names = {os.path.basename(f[0]): f for f in files}
    if mate is None:
        for key in (f"{srr}.fastq.gz", f"{srr}_1.fastq.gz"):
            if key in names:
                return names[key]
        return files[0]
    return names[f"{srr}_{mate}.fastq.gz"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------- steps
def step_fetch(args, ds, ctx):
    raw = os.path.join(ctx["dir"], "raw")
    os.makedirs(raw, exist_ok=True)
    for s in ctx["samples"].values():
        out = os.path.join(raw, f"{s['sample']}.fq.gz")
        if os.path.exists(out):
            continue
        local = local_fastq(ds, s)
        if local:
            os.symlink(local, out)
            log(f"{s['sample']}: local FASTQ {local}", ctx["dir"])
            continue
        mate = sense_mate(s)
        parts = []
        for srr in s["runs"]:
            part = os.path.join(raw, f"{srr}.part.fq.gz")
            if not fetch_sracha(args, ctx, s, srr, mate, part):
                fetch_ena(args, ctx, s, srr, mate, part)
            parts.append(part)
        # gzip members concatenate into a valid gzip file
        with open(out + ".tmp", "wb") as fo:
            for part in parts:
                with open(part, "rb") as fi:
                    shutil.copyfileobj(fi, fo, 1 << 22)
        os.replace(out + ".tmp", out)
        for part in parts:
            os.remove(part)
        log(f"{s['sample']}: {len(parts)} run(s) pooled ({'R%d' % mate if mate else 'SE'}) -> {out}", ctx["dir"])


S3_SRA = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}"


def fetch_sracha(args, ctx, s, srr, mate, part):
    """SRA object from the NCBI open-data bucket (one curl connection: sracha's parallel range requests
    fail on this network), decoded with ``sracha fastq`` (strict checks); spot count checked against
    the manifest."""
    raw = os.path.dirname(part)
    tmp = os.path.join(raw, f"{srr}_sracha")
    dl_log = os.path.join(raw, "download.log")
    os.makedirs(tmp, exist_ok=True)
    expected = s["run_reads"][srr]
    check_disk(args, 4 * 0.6 * expected * 60, f"download {srr}")  # rough: ~60 B per read gzipped
    rc = run(f"curl -sS --retry 10 --retry-connrefused --retry-delay 30 -C - -o {tmp}/{srr}.sra "
             f"{S3_SRA.format(srr)}", dl_log, rec(ctx, "fetch", s["sample"], "download", "s3_sra"), check=False)
    if rc == 0:
        split = "split-files" if mate else "split-spot"
        rc = run(f"sracha fastq {tmp}/{srr}.sra --split {split} -O {tmp} -t 6 --no-progress -q",
                 dl_log, rec(ctx, "fetch", s["sample"], "download", "sracha_fastq"), env="clips4u-bench",
                 check=False)
    src = os.path.join(tmp, f"{srr}_{mate}.fastq.gz" if mate else f"{srr}.fastq.gz")
    ok = rc == 0 and os.path.exists(src)
    if ok:
        n = int(subprocess.run(f"zcat {src} | wc -l", shell=True, capture_output=True, text=True).stdout) // 4
        ok = n == expected
        if not ok:
            log(f"{srr}: sracha wrote {n} reads, manifest says {expected}", ctx["dir"])
    if ok:
        os.replace(src, part)
    else:
        log(f"{srr}: S3 + sracha failed (rc {rc}), falling back to ENA FASTQ", ctx["dir"])
    shutil.rmtree(tmp, ignore_errors=True)
    return ok


def fetch_ena(args, ctx, s, srr, mate, part):
    url, sum_, size = pick_file(ena_files(srr), srr, mate)
    check_disk(args, 3 * size, f"download {srr}")
    dl_log = os.path.join(os.path.dirname(part), "download.log")
    for attempt in range(6):  # EBI FTP refuses connections / truncates now and then
        rc = run(f"curl -sS --retry 10 --retry-connrefused --retry-delay 30 -C - -o {part} https://{url}",
                 dl_log, rec(ctx, "fetch", s["sample"], "download", "ena_fastq"), check=False)
        if rc == 0 and md5(part) == sum_:
            return
        log(f"{srr}: ENA download attempt {attempt + 1} failed (rc {rc}), retrying", ctx["dir"])
        if rc == 0 and os.path.exists(part):  # complete but corrupt: start over
            os.remove(part)
        time.sleep(60 * (attempt + 1))
    raise RuntimeError(f"{srr}: download failed (S3/sracha and ENA)")


def local_fastq(ds, s):
    """FASTQs already on disk from earlier phases (ZFP36 test data, La/SSB)."""
    known = {"SRR1046759": os.path.join(REPO, "test_data", "ZFP36.fq.gz"),
             "SRR4301753": "/DATA/CLIPs4U_runs/data/SSB_T1.fq.gz"}
    if len(s["runs"]) == 1 and s["runs"][0] in known and os.path.exists(known[s["runs"][0]]):
        return known[s["runs"][0]]
    return None


def step_detect(args, ds, ctx):
    d = os.path.join(ctx["dir"], "detect")
    os.makedirs(d, exist_ok=True)
    for s in ctx["samples"].values():
        fq = os.path.join(ctx["dir"], "raw", f"{s['sample']}.fq.gz")
        out = os.path.join(d, f"{s['sample']}.txt")
        if not os.path.exists(fq):  # not downloaded yet: stream the first reads of the first run from ENA
            fq = os.path.join(d, f"{s['sample']}.head.fq.gz")
            srr = s["runs"][0]
            want = min(args.probe, s["run_reads"][srr])
            for attempt in range(8):  # EBI FTP refuses / cuts connections now and then
                if os.path.exists(fq) and count_reads(fq) >= want:
                    break
                url = pick_file(ena_files(srr), srr, sense_mate(s))[0]
                subprocess.run(f"curl -sS --retry 10 --retry-connrefused https://{url} 2>/dev/null | "
                               f"(zcat 2>/dev/null || true) | head -n {4 * want} | gzip -c > {fq}", shell=True)
                time.sleep(15 * attempt)
            else:
                log(f"{s['sample']}: ENA probe incomplete ({count_reads(fq)} of {want} reads)", ctx["dir"])
                continue
        subprocess.run(f"python {REPO}/benchmark/datasets/detect_adapter.py {fq} --json {out[:-4]}.json > {out}",
                       shell=True, check=True)
        print(open(out).read())


def count_reads(fq):
    with gzip.open(fq, "rt") as fh:
        try:
            return sum(1 for _ in fh) // 4
        except (EOFError, OSError):
            return 0


def sub_tag(args):
    return f"sub{args.sub // 1_000_000}M"


def step_subsample(args, ds, ctx):
    for s in ctx["samples"].values():
        if s["reads"] <= args.deep:
            continue
        fq = os.path.join(ctx["dir"], "raw", f"{s['sample']}.fq.gz")
        out = os.path.join(ctx["dir"], "raw", f"{s['sample']}.{sub_tag(args)}.fq.gz")
        if os.path.exists(out):
            continue
        frac = min(1.0, 1.05 * args.sub / s["reads"])
        check_disk(args, os.path.getsize(fq) * frac, "subsample")
        run(f"seqkit sample -s 11 -p {frac:.5f} {fq} 2>/dev/null | seqkit head -n {args.sub} | "
            f"pigz -p 4 > {out}.tmp && mv {out}.tmp {out}",
            os.path.join(ctx["dir"], "raw", "subsample.log"), rec(ctx, "subsample", s["sample"], "subsample"))
        log(f"{s['sample']}: {s['reads'] / 1e6:.0f} M reads -> {args.sub / 1e6:.0f} M subsample", ctx["dir"])


def variants(args, ctx):
    """variant name -> {sample: fastq}."""
    raw = os.path.join(ctx["dir"], "raw")
    out = {"full": {s: os.path.join(raw, f"{s}.fq.gz") for s in ctx["samples"]}}
    deep = {s: os.path.join(raw, f"{s}.{sub_tag(args)}.fq.gz") for s, v in ctx["samples"].items()
            if v["reads"] > args.deep}
    if deep:
        out[sub_tag(args)] = deep
    return {k: v for k, v in out.items() if not args.variant or k in args.variant}


def rec(ctx, variant, sample, caller, step=None):
    return {"dataset": ctx["id"], "variant": variant, "sample": sample, "caller": caller, "step": step or caller,
            "_ds_dir": ctx["dir"], "_root": ctx["dir"]}


def clips4u_config(ctx, fastqs, path, sheet):
    st = ctx["settings"]
    with open(sheet, "w") as fh:
        fh.write("sample\tfastq\n")
        for s, fq in fastqs.items():
            fh.write(f"{s}\t{os.path.realpath(fq)}\n")
    cfg = {"samplesheet": sheet, "threads": ctx["threads"], "peak_caller": "both",
           "three_prime_adapter": st["three_prime_adapter"], "five_prime_adapter": st["five_prime_adapter"],
           "umi": st["umi"], "CONVERSION": st["conversion"] or "T>C",
           "nextseq": st["nextseq"].lower() in ("true", "1", "yes")}
    for key in ("cutadapt_params1", "cutadapt_params2"):
        if st[key]:
            cfg[key] = st[key]
    extra = sorted({a for s, a in sample_adapters(st).items() if s in fastqs} - {st["three_prime_adapter"]})
    if extra:  # per-sample barcoded 3' adapters: cutadapt takes the best-matching one per read
        cfg["cutadapt_params1"] = " ".join(f"-a {a}" for a in extra) + " " + cfg.get(
            "cutadapt_params1", "-n 3 -m 15 -M 50 --max-n 1")
    for kv in filter(None, st["clips4u_extra"].split(";")):
        k, v = kv.split("=", 1)
        cfg[k.strip()] = v.strip()
    with open(path, "w") as fh:  # JSON is valid YAML
        json.dump(cfg, fh, indent=1)


def sample_adapters(st):
    """dataset_settings.tsv column sample_adapter3: "GSM1,GSM2=ADAPTER|GSM3=ADAPTER2" (barcoded libraries)."""
    out = {}
    for part in filter(None, st.get("sample_adapter3", "").split("|")):
        samples, adapter = part.split("=")
        for s in samples.split(","):
            out[s.strip()] = adapter.strip()
    return out


def run_clips4u(args, ctx, variant, fastqs, vdir):
    work = os.path.join(vdir, "clips4u")
    os.makedirs(work, exist_ok=True)
    cfg = os.path.join(vdir, "clips4u_config.yaml")
    clips4u_config(ctx, fastqs, cfg, os.path.join(vdir, "samplesheet.tsv"))
    targets = ["all"]
    for s in fastqs:
        targets += [f"annot/{s}_consensus_clusters.tsv", f"pcliptools/{s}.input.bam",
                    f"pcliptools/{s}.input.bam.bai"]
    done = os.path.join(vdir, ".clips4u.done")
    if os.path.exists(done):
        return
    check_disk(args, sum(os.path.getsize(f) for f in fastqs.values()) * 4, "CLIPs4U run")
    run(f"python -m snakemake --snakefile {REPO}/workflow/Snakefile --directory {work} --configfile {cfg} "
        f"--cores {ctx['threads']} --resources mem_mb={snakemake_mem_mb()} --rerun-incomplete {' '.join(targets)}",
        os.path.join(vdir, "clips4u.log"), rec(ctx, variant, "*", "clips4u"), env="clips4u-full")
    open(done, "w").close()


def expanded_bam(ctx, variant, s, vdir):
    out = os.path.join(vdir, "expanded", f"{s}.bam")
    if not os.path.exists(out + ".bai"):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        run(f"python {REPO}/benchmark/peak_callers/expand_collapsed_bam.py "
            f"{vdir}/clips4u/pcliptools/{s}.input.bam {out}", os.path.join(vdir, "expanded", f"{s}.log"),
            rec(ctx, variant, s, "expand"), env="clips4u-bench")
    return out


def run_wavclusterr(args, ctx, variant, s, vdir):
    out = os.path.join(vdir, "wavclusterr", f"{s}.bed")
    if os.path.exists(out):
        return
    os.makedirs(os.path.dirname(out), exist_ok=True)
    bam = expanded_bam(ctx, variant, s, vdir)
    subst = (ctx["settings"]["conversion"] or "T>C").replace(">", "")
    workers = wavclusterr_workers(bam, ctx["threads"])
    log(f"{variant} {s} wavclusterr: {workers} worker(s)", ctx["dir"])
    run(f"Rscript {REPO}/benchmark/peak_callers/run_wavclusterr.R {bam} {EXT}/genome.fa {out}.tmp 10 "
        f"{workers} {subst} && mv {out}.tmp {out}", os.path.join(vdir, "wavclusterr", f"{s}.log"),
        rec(ctx, variant, s, "wavclusterr"), env="clips4u-bench")
    # a forked worker that dies (out of memory, killed) only gives an mclapply warning and wavClusteR goes on
    # without the chromosomes of that worker: treat as a failure
    with open(os.path.join(vdir, "wavclusterr", f"{s}.log")) as fh:
        if "did not deliver a result" in fh.read():
            os.replace(out, out + ".incomplete")
            raise RuntimeError(f"wavClusteR {s}: a worker did not deliver a result (calls incomplete); "
                               f"{out}.incomplete kept")


def run_clipper(args, ctx, variant, s, vdir):
    out = os.path.join(vdir, "clipper", f"{s}.bed")
    if os.path.exists(out):
        return
    d = os.path.join(vdir, "clipper", f"{s}_datadir")
    os.makedirs(os.path.join(d, "regions"), exist_ok=True)
    bam = expanded_bam(ctx, variant, s, vdir)
    gff = f"{CLIPPER_SPECIES}.AS.STRUCTURE.COMPILED.gff"
    for f in os.listdir(os.path.join(CLIPPER_DATA, "regions")):
        if f.startswith("GRCh38_") and not os.path.exists(os.path.join(d, "regions", f)):
            os.symlink(os.path.join(CLIPPER_DATA, "regions", f), os.path.join(d, "regions", f))
    # CLIPper walks every gene of its GFF (~2 h per sample genome-wide). Only genes with at least
    # --clipper-min-reads reads on their strand are kept (CLIPper itself needs >= 3 reads to fit a section;
    # PUM2 ran with 1, later datasets with 10)
    run(f"bedtools intersect -c -s -a {CLIPPER_DATA}/{gff} -b {bam} | "
        f"awk -F'\\t' -v OFS='\\t' '$10 >= {args.clipper_min_reads}' | cut -f1-9 > {d}/{gff}",
        os.path.join(vdir, "clipper", f"{s}.log"), rec(ctx, variant, s, "clipper", "clipper_genes"),
        env="clips4u-bench")
    run(f"clipper -b {bam} -s {CLIPPER_SPECIES} -o {out}.tmp --datadir {d} --processors {ctx['threads']} "
        f"&& mv {out}.tmp {out}", os.path.join(vdir, "clipper", f"{s}.log"),
        rec(ctx, variant, s, "clipper"), env="clips4u-clipper")


def run_pcliptools_upstream(args, ctx, variant, s, fq, vdir):
    st = ctx["settings"]
    d = os.path.join(vdir, "pcliptools_upstream", s)
    out = os.path.join(d, f"{s}.readgroup-stat.tsv")
    if os.path.exists(out):
        return
    if (st["conversion"] or "T>C") != "T>C":
        log(f"{s}: upstream PCLIPtools tests T>C only; skipped for {st['conversion']}", ctx["dir"])
        return
    os.makedirs(d, exist_ok=True)
    check_disk(args, os.path.getsize(fq) * 3, "upstream PCLIPtools")
    a5 = f"-F {st['up_adapter5']}" if st["up_adapter5"] else ""
    run(f"bash {UPSTREAM}/bin/pcliptools-align -i {os.path.realpath(fq)} -n {s} -g {RES}/star_index "
        f"-f {RES}/genome.fa -T {sample_adapters(st).get(s) or st['up_adapter3'] or st['three_prime_adapter']} {a5} -u {st['up_umi'] or 0} "
        f"-t {ctx['threads']} -R 40", os.path.join(d, "align.log"),
        rec(ctx, variant, s, "pcliptools", "pcliptools_align"), env="clips4u-bench", cwd=d)
    run(f"bash {UPSTREAM}/bin/pcliptools-cluster -b {s}.bam -n {s} -g {UPSTREAM}/gencode50_biotype.gtf.gz "
        f"-f {RES}/genome.fa -t {ctx['threads']}", os.path.join(d, "cluster.log"),
        rec(ctx, variant, s, "pcliptools", "pcliptools_cluster"), env="clips4u-bench", cwd=d)


def standardise(ctx, variant, s, vdir):
    """<variant>/calls/<caller>/<sample>.bed: BED6 (0-based), name, score as given by the caller."""
    w = os.path.join(vdir, "clips4u", "genome_viewer_files")
    srcs = {"clips4u_paralyzer": os.path.join(w, f"{s}_clusters_filtered.bed"),
            "clips4u_pcliptools": os.path.join(w, f"{s}_pcliptools_clusters_filtered.bed"),
            "clips4u_consensus": os.path.join(w, f"{s}_consensus_both.bed"),
            "wavclusterr": os.path.join(vdir, "wavclusterr", f"{s}.bed"),
            "clipper": os.path.join(vdir, "clipper", f"{s}.bed")}
    counts = {}
    for caller, src in srcs.items():
        if os.path.exists(src):
            rows = [ln.rstrip("\n").split("\t")[:6] for ln in open(src)
                    if ln.strip() and not ln.startswith(("track", "#", "browser"))]
            counts[caller] = write_bed(vdir, caller, s, rows)
    up = os.path.join(vdir, "pcliptools_upstream", s, f"{s}.readgroup-stat.tsv")
    if os.path.exists(up):
        with open(up) as fh:
            header = fh.readline().lstrip("#").rstrip("\n").split("\t")
            rows = []
            for ln in fh:
                r = dict(zip(header, ln.rstrip("\n").split("\t")))
                if float(r["FDR"]) <= 0.05:
                    rows.append([r["chr"], r["start"], r["end"], r["group_name"], r["FDR"], r["strand"]])
        counts["pcliptools_upstream"] = write_bed(vdir, "pcliptools_upstream", s, rows)
    return counts


def write_bed(vdir, caller, s, rows):
    d = os.path.join(vdir, "calls", caller)
    os.makedirs(d, exist_ok=True)
    rows.sort(key=lambda r: (r[0], int(r[1]), int(r[2])))
    with open(os.path.join(d, f"{s}.bed"), "w") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return len(rows)


def step_run(args, ds, ctx):
    if ctx["settings"]["status"] != "ready":
        sys.exit(f"{ds}: settings status is '{ctx['settings']['status']}', not 'ready' "
                 "(run detect and fill benchmark/datasets/dataset_settings.tsv)")
    callers = args.callers.split(",")
    summary = {}
    for variant, fastqs in variants(args, ctx).items():
        vdir = os.path.join(ctx["dir"], variant)
        os.makedirs(vdir, exist_ok=True)
        log(f"{variant}: {len(fastqs)} sample(s), callers {callers}", ctx["dir"])
        if "clips4u" in callers or "wavclusterr" in callers or "clipper" in callers:
            run_clips4u(args, ctx, variant, fastqs, vdir)
        for s, fq in fastqs.items():
            for caller, fn in (("pcliptools", lambda: run_pcliptools_upstream(args, ctx, variant, s, fq, vdir)),
                               ("wavclusterr", lambda: run_wavclusterr(args, ctx, variant, s, vdir)),
                               ("clipper", lambda: run_clipper(args, ctx, variant, s, vdir))):
                if caller == "clipper" and variant != "full" and not args.clipper_all_variants:
                    continue  # CLIPper is the slowest caller: full depth only
                if caller in callers:
                    try:
                        fn()
                    except RuntimeError as e:  # one failing caller does not stop the others
                        log(f"{variant} {s} {caller}: {e}", ctx["dir"])
            summary[f"{variant}/{s}"] = standardise(ctx, variant, s, vdir)
            log(f"{variant} {s}: {summary[f'{variant}/{s}']}", ctx["dir"])
    with open(os.path.join(ctx["dir"], "calls_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)


def aligned_only(ctx):
    """Kept BAMs hold aligned reads only: drop unmapped records if a BAM has any (STAR and the CLIPs4U
    selection step write none; this guards against changed tool defaults)."""
    sam = os.path.expanduser("~/miniconda3/envs/clips4u-bench/bin/samtools")
    for root, _d, files in os.walk(ctx["dir"]):
        for f in files:
            if not f.endswith(".bam"):
                continue
            bam = os.path.join(root, f)
            n = subprocess.run([sam, "view", "-c", "-f", "4", bam], capture_output=True, text=True).stdout.strip()
            if n and int(n) > 0:
                subprocess.run(f"{sam} view -b -F 4 -o {bam}.tmp {bam} && mv {bam}.tmp {bam} && {sam} index {bam}",
                               shell=True, check=True)
                log(f"clean: {int(n)} unmapped records removed from {bam}", ctx["dir"])


def step_clean(args, ds, ctx):
    before = du_bytes(ctx["dir"])
    for variant in variants(args, ctx):
        vdir = os.path.join(ctx["dir"], variant)
        shutil.rmtree(os.path.join(vdir, "expanded"), ignore_errors=True)
        work = os.path.join(vdir, "clips4u")
        for sub in ("reads", "ali", ".snakemake"):
            shutil.rmtree(os.path.join(work, sub), ignore_errors=True)
        pc = os.path.join(work, "pcliptools")
        if os.path.isdir(pc):
            for f in os.listdir(pc):
                if ".input.bam" in f:
                    os.remove(os.path.join(pc, f))
        up = os.path.join(vdir, "pcliptools_upstream")
        if os.path.isdir(up):
            for s in os.listdir(up):
                for f in os.listdir(os.path.join(up, s)):
                    if f.endswith((".fa.gz", ".bedg.gz")):  # STAR BAM kept (alignment analyses for the paper)
                        os.remove(os.path.join(up, s, f))
    shutil.rmtree(os.path.join(ctx["dir"], "raw"), ignore_errors=True)
    aligned_only(ctx)
    log(f"clean: {before / 1e9:.1f} -> {du_bytes(ctx['dir']) / 1e9:.1f} GB", ctx["dir"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["fetch", "detect", "subsample", "run", "clean", "all"])
    ap.add_argument("datasets", nargs="+")
    ap.add_argument("--root", default="/DATA/CLIPs4U_runs/bench")
    ap.add_argument("--runs-root", default="/DATA/CLIPs4U_runs", help="directory the disk budget applies to")
    ap.add_argument("--budget-gb", type=float, default=200)
    ap.add_argument("--threads", type=int, default=14)
    ap.add_argument("--callers", default=",".join(CALLERS))
    ap.add_argument("--variant", action="append", help="only this variant (full / sub50M); repeatable")
    ap.add_argument("--deep", type=int, default=60_000_000, help="samples above this also run subsampled")
    ap.add_argument("--sub", type=int, default=50_000_000, help="subsample size")
    ap.add_argument("--clipper-min-reads", type=int, default=10,
                    help="CLIPper runs on genes with at least this many reads on their strand")
    ap.add_argument("--clipper-all-variants", action="store_true",
                    help="also run CLIPper on subsampled variants (default: full depth only)")
    ap.add_argument("--probe", type=int, default=200_000, help="reads streamed for detect without a download")
    args = ap.parse_args()
    for ds in args.datasets:
        _, settings, samples = load_dataset(ds)
        if settings["status"] == "dropped":
            log(f"{ds}: dropped (dataset_settings.tsv), skipped")
            continue
        ctx = {"id": ds, "dir": os.path.join(args.root, ds), "settings": settings, "samples": samples,
               "threads": args.threads}
        os.makedirs(ctx["dir"], exist_ok=True)
        with open(os.path.join(ctx["dir"], "samples.tsv"), "w") as fh:
            fh.write("sample\trbp\treplicate\trole\truns\treads\n")
            for s in samples.values():
                fh.write(f"{s['sample']}\t{s['rbp']}\t{s['replicate']}\t{s['role']}\t{','.join(s['runs'])}\t"
                         f"{s['reads']}\n")
        steps = ["fetch", "detect", "subsample", "run", "clean"] if args.step == "all" else [args.step]
        for st in steps:
            log(f"{ds}: {st} (disk {du_bytes(args.runs_root) / 1e9:.1f} GB of {args.budget_gb:.0f})", ctx["dir"])
            globals()[f"step_{st}"](args, ds, ctx)
        log(f"{ds}: done", ctx["dir"])


if __name__ == "__main__":
    main()
