#!/usr/bin/env python
"""Knockdown / knockout RNA-seq for the Phase 6 validation: stream download -> salmon -> delete FASTQ.

    python benchmark/rnaseq/quantify_rnaseq.py <dataset_id> [<dataset_id> ...] [--threads 6]   (env: clips4u-bench)

Per run of benchmark/datasets/rnaseq_manifest.tsv: SRA object from the NCBI S3 bucket (curl), decoded with
sracha (spot count checked against the manifest), salmon quant against GENCODE v50 transcripts
with the genome as decoy (<root>/salmon_gencode50_decoy; waits while a STAR job runs or less than
--min-free-gb RAM is available), library type detected: -l A; paired-end: --seqBias --gcBias), FASTQ and SRA
deleted immediately. Runs of one GSM are quantified together (one replicate). Output:
<root>/<dataset>/<gsm>/quant.sf (+ lib_format_counts.json, logs), <root>/<dataset>/samples.tsv (with the
manifest's batch column),
<root>/<dataset>/resources.tsv. The disk budget of the benchmark (--budget-gb, default 200) is checked
before each download.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.expanduser("~/miniconda3/envs/clips4u-bench/bin")
S3 = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}"


def du(path):
    out = subprocess.run(["du", "-sb", path], capture_output=True, text=True).stdout.split()
    return int(out[0]) if out else 0


def mem_available_gb():
    with open("/proc/meminfo") as fh:
        return next(int(l.split()[1]) for l in fh if l.startswith("MemAvailable")) / 1048576


def log(msg, path):
    line = f"{time.strftime('%F %T')} {msg}"
    print(line, flush=True)
    with open(path, "a") as fh:
        fh.write(line + "\n")


def timed(cmd, logfile, res, row):
    t = logfile + ".time"
    with open(logfile, "a") as fh:
        fh.write(f"\n### {time.strftime('%F %T')} {cmd}\n")
        fh.flush()
        p = subprocess.run(["/usr/bin/time", "-f", "%e\t%M", "-o", t, "bash", "-c", cmd], stdout=fh,
                           stderr=subprocess.STDOUT)
    try:
        wall, rss = open(t).read().strip().splitlines()[-1].split("\t")
    except (OSError, ValueError, IndexError):
        wall, rss = "NA", "0"
    new = not os.path.exists(res)
    with open(res, "a") as fh:
        if new:
            fh.write("time\tdataset\tsample\trun\tstep\twall_s\tmax_rss_gb\texit\n")
        fh.write(f"{time.strftime('%F %T')}\t{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t{wall}\t"
                 f"{int(rss) / 1048576:.2f}\t{p.returncode}\n")
    return p.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datasets", nargs="+")
    ap.add_argument("--root", default="/DATA/CLIPs4U_runs/bench/_rnaseq")
    ap.add_argument("--runs-root", default="/DATA/CLIPs4U_runs")
    ap.add_argument("--budget-gb", type=float, default=200)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--min-free-gb", type=float, default=28, help="wait before salmon until this much RAM is available")
    ap.add_argument("--index", default="salmon_gencode50_decoy",
                    help="salmon index in --root (default: decoy-aware, genome as decoy)")
    a = ap.parse_args()
    index = os.path.join(a.root, a.index)
    rows = list(csv.DictReader(open(os.path.join(REPO, "benchmark", "datasets", "rnaseq_manifest.tsv")), delimiter="\t"))
    for ds in a.datasets:
        runs = [r for r in rows if r["dataset_id"] == ds]
        if not runs:
            sys.exit(f"unknown dataset {ds}")
        d = os.path.join(a.root, ds)
        os.makedirs(d, exist_ok=True)
        dlog, res = os.path.join(d, "driver.log"), os.path.join(d, "resources.tsv")
        gsms = {}
        for r in runs:
            gsms.setdefault(r["gsm"], []).append(r)
        with open(os.path.join(d, "samples.tsv"), "w") as fh:
            fh.write("sample\tcondition\tperturbation\treplicate\truns\treads\tlayout\tprotocol\tbatch\n")
            for g, rr in gsms.items():
                fh.write(f"{g}\t{rr[0]['condition/role']}\t{rr[0]['perturbation']}\t{rr[0]['replicate']}\t"
                         f"{','.join(x['srr'] for x in rr)}\t{sum(int(x['read_count']) for x in rr)}\t"
                         f"{rr[0]['layout']}\t{rr[0]['library_protocol']}\t{rr[0].get('batch') or ''}\n")
        for g, rr in gsms.items():
            out = os.path.join(d, g)
            if os.path.exists(os.path.join(out, "quant.sf")):
                continue
            tmp = os.path.join(d, f"_tmp_{g}")
            os.makedirs(tmp, exist_ok=True)
            paired = rr[0]["layout"] == "PAIRED"
            fq1, fq2 = [], []
            for r in rr:
                srr = r["srr"]
                need = 3 * int(r["fastq_bytes"] or 0)
                used = du(a.runs_root)
                if used + need > a.budget_gb * 1e9:
                    sys.exit(f"DISK BUDGET: {used / 1e9:.1f} GB used, {srr} needs ~{need / 1e9:.1f} GB; stopping")
                sra = os.path.join(tmp, f"{srr}.sra")
                for attempt in range(5):
                    rc = timed(f"curl -sS --retry 10 --retry-connrefused --retry-delay 30 -C - -o {sra} {S3.format(srr)}",
                               os.path.join(d, "download.log"), res, (ds, g, srr, "s3_sra"))
                    if rc == 0:
                        break
                    time.sleep(60 * (attempt + 1))
                split = "split-files" if paired else "split-spot"
                rc = timed(f"{BIN}/sracha fastq {sra} --split {split} -O {tmp} -t {a.threads} --no-progress -q",
                           os.path.join(d, "download.log"), res, (ds, g, srr, "sracha_fastq"))
                os.remove(sra)
                if rc:
                    sys.exit(f"{srr}: sracha failed")
                f1 = os.path.join(tmp, f"{srr}_1.fastq.gz" if paired else f"{srr}.fastq.gz")
                n = int(subprocess.run(f"zcat {f1} | wc -l", shell=True, capture_output=True, text=True).stdout) // 4
                if n != int(r["read_count"]):
                    sys.exit(f"{srr}: {n} reads, manifest {r['read_count']}")
                fq1.append(f1)
                if paired:
                    fq2.append(os.path.join(tmp, f"{srr}_2.fastq.gz"))
            # decoy-aware salmon needs ~20 GB: never next to a STAR job (~30 GB), and only with enough free memory
            # (wavClusteR next to the benchmark queue can hold 40+ GB; OOM crash 2026-12-16)
            while (subprocess.run(["pgrep", "-x", "STAR"], capture_output=True).returncode == 0
                   or mem_available_gb() < a.min_free_gb):
                time.sleep(60)
            reads = f"-1 {' '.join(fq1)} -2 {' '.join(fq2)} --seqBias --gcBias" if paired else f"-r {' '.join(fq1)}"
            rc = timed(f"{BIN}/salmon quant -i {index} -l A {reads} -p {a.threads} --validateMappings -o {out}",
                       os.path.join(d, f"salmon_{g}.log"), res, (ds, g, ",".join(x["srr"] for x in rr), "salmon"))
            shutil.rmtree(tmp, ignore_errors=True)
            if rc:
                sys.exit(f"{g}: salmon failed")
            import json
            lib = json.load(open(os.path.join(out, "lib_format_counts.json")))
            meta = json.load(open(os.path.join(out, "aux_info", "meta_info.json")))
            log(f"{g}: {meta['num_processed']} reads, {meta['percent_mapped']:.1f}% mapped, library "
                f"{lib['expected_format']} (compatible {lib['compatible_fragment_ratio']:.2f})", dlog)
        log(f"{ds}: done", dlog)


if __name__ == "__main__":
    main()
