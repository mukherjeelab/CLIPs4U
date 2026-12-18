#!/usr/bin/env python
"""Ribo-seq + RNA-seq CDS counts for translation efficiency (Phase 6 validation; env clips4u-bench).

    python benchmark/rnaseq/riboseq_counts.py <dataset_id> [...] [--threads 6]

Per run of benchmark/datasets/te_manifest.tsv: SRA object from the NCBI S3 bucket, sracha FASTQ (spot count
checked), then
  1. cutadapt: 3' adapter (adapter_3p: a sequence; 'none' = deposited trimmed; 'auto' = detected on the first
     200,000 reads from known small-RNA / ribo-seq adapters, stops if none is found), quality 20, trailing Ns;
     random nucleotides of the library kit removed (random_nt "5p,3p", e.g. NEXTflex small RNA "4,4"; they
     stop end-to-end alignment); footprints (Ribo) kept at 25-35 nt, RNA-seq reads >= 20 nt;
  2. bowtie2 (end-to-end, sensitive) against the small-RNA contigs (rRNA, tRNAs, snRNAs ...; te_ref/contam):
     matching reads removed;
  3. bowtie2 to one canonical transcript per protein-coding gene (te_ref/cds_tx; build_cds_reference.py),
     MAPQ >= 10; footprints sense strand only (--norc); RNA-seq either strand (dUTP libraries are antisense);
  4. counts per gene: footprints by P-site (5' end + 12 nt), RNA-seq by read midpoint, inside the CDS without
     its first 15 and last 5 codons (initiation / termination peaks).
FASTQ deleted after counting. Output <root>/<dataset>/<gsm>/cds_counts.tsv (gene, counts) and qc.json (read
numbers per step, footprint length distribution and P-site frame shares: frame 0 >> 1, 2 = real footprints),
<root>/<dataset>/samples.tsv (sample, assay, perturbation, replicate) and resources.tsv.
"""
import argparse
import collections
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import quantify_rnaseq as q  # noqa: E402  (S3 URL, timed(), du(), log())

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FULL = os.path.expanduser("~/miniconda3/envs/clips4u-full/bin")
ADAPTERS = {"truseq_smallrna": "TGGAATTCTCGGGTGCCAAGG", "ingolia_linker": "CTGTAGGCACCATCAAT",
            "truseq_universal": "AGATCGGAAGAGC", "nextflex_qiaseq": "AACTGTAGGCACCATCAAT",
            "polyA": "AAAAAAAAAAAAAAA"}
PSITE = 12
SKIP5, SKIP3 = 45, 15


def detect_adapter(fq, n=200000):
    seen = collections.Counter()
    with gzip.open(fq, "rt") as fh:
        for i, ln in enumerate(fh):
            if i // 4 >= n:
                break
            if i % 4 == 1:
                for k, a in ADAPTERS.items():
                    if a[:10] in ln:
                        seen[k] += 1
    k, c = seen.most_common(1)[0] if seen else (None, 0)
    return (ADAPTERS[k], k, c / n) if c / n >= 0.1 else (None, dict(seen), c / n)


def count(sam_cmd, cds, ribo):
    counts, frame, lens = collections.Counter(), collections.Counter(), collections.Counter()
    n = 0
    p = subprocess.Popen(sam_cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for ln in p.stdout:
        if ln[0] == "@":
            continue
        f = ln.split("\t", 10)
        flag, tid, pos, mapq = int(f[1]), f[2], int(f[3]) - 1, int(f[4])
        if flag & 4 or mapq < 10 or tid not in cds:
            continue
        n += 1
        gene, a, b = cds[tid]
        rlen = len(f[9])
        if ribo:
            x = pos + PSITE
            lens[rlen] += 1
        else:
            x = pos + rlen // 2
        if a + SKIP5 <= x < b - SKIP3:
            counts[gene] += 1
            if ribo:
                frame[(x - a) % 3] += 1
    if p.wait():
        raise RuntimeError(f"alignment pipe failed: {sam_cmd}")
    return counts, n, frame, lens


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datasets", nargs="+")
    ap.add_argument("--root", default="/DATA/CLIPs4U_runs/bench/_rnaseq")
    ap.add_argument("--runs-root", default="/DATA/CLIPs4U_runs")
    ap.add_argument("--budget-gb", type=float, default=200)
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    ref = os.path.join(a.root, "te_ref")
    cds = {}
    for r in csv.DictReader(open(os.path.join(ref, "cds_tx.tsv")), delimiter="\t"):
        cds[r["tid"]] = (r["gene"], int(r["cds_start"]), int(r["cds_end"]))
    rows = list(csv.DictReader(open(os.path.join(REPO, "benchmark", "datasets", "te_manifest.tsv")), delimiter="\t"))
    for ds in a.datasets:
        runs = [r for r in rows if r["dataset_id"] == ds]
        if not runs:
            sys.exit(f"unknown dataset {ds}")
        d = os.path.join(a.root, ds)
        os.makedirs(d, exist_ok=True)
        dlog, res = os.path.join(d, "driver.log"), os.path.join(d, "resources.tsv")
        with open(os.path.join(d, "samples.tsv"), "w") as fh:
            fh.write("sample\tassay\tperturbation\treplicate\trun\n")
            for r in runs:
                fh.write(f"{r['gsm']}\t{r['assay']}\t{r['perturbation']}\t{r['replicate']}\t{r['srr']}\n")
        for r in runs:
            g, srr, ribo = r["gsm"], r["srr"], r["assay"] == "Ribo"
            out = os.path.join(d, g)
            if os.path.exists(os.path.join(out, "cds_counts.tsv")):
                continue
            if r["layout"] != "SINGLE":
                sys.exit(f"{srr}: only single-end runs are handled")
            tmp = os.path.join(d, f"_tmp_{g}")
            os.makedirs(tmp, exist_ok=True)
            os.makedirs(out, exist_ok=True)
            need = 3e6 * float(r["sra_size_mb"])
            used = q.du(a.runs_root)
            if used + need > a.budget_gb * 1e9:
                sys.exit(f"DISK BUDGET: {used / 1e9:.1f} GB used, {srr} needs ~{need / 1e9:.1f} GB; stopping")
            sra = os.path.join(tmp, f"{srr}.sra")
            for attempt in range(5):
                if q.timed(f"curl -sS --retry 10 --retry-connrefused --retry-delay 30 -C - -o {sra} {q.S3.format(srr)}",
                           os.path.join(d, "download.log"), res, (ds, g, srr, "s3_sra")) == 0:
                    break
                time.sleep(60 * (attempt + 1))
            rc = q.timed(f"{q.BIN}/sracha fastq {sra} --split split-spot -O {tmp} -t {a.threads} --no-progress -q",
                         os.path.join(d, "download.log"), res, (ds, g, srr, "sracha_fastq"))
            os.remove(sra)
            fq = os.path.join(tmp, f"{srr}.fastq.gz")
            if rc or not os.path.exists(fq):
                sys.exit(f"{srr}: sracha failed")
            n = int(subprocess.run(f"zcat {fq} | wc -l", shell=True, capture_output=True, text=True).stdout) // 4
            if n != int(r["read_count"]):
                sys.exit(f"{srr}: {n} reads, manifest {r['read_count']}")
            qc = {"reads": n, "assay": r["assay"]}
            ad = r["adapter_3p"]
            if ad == "auto":
                seq, name, share = detect_adapter(fq)
                if seq is None:
                    sys.exit(f"{srr}: no known 3' adapter in >= 10% of reads ({name}, {share:.2f}); set adapter_3p")
                q.log(f"{g}: adapter {name} ({seq}) in {100 * share:.0f}% of reads", dlog)
                ad, qc["adapter"] = seq, f"{name} {share:.2f}"
            trimmed = os.path.join(tmp, "trimmed.fq.gz")
            lim = "-m 25 -M 35" if ribo else "-m 20"
            # random nucleotides from the library kit (manifest random_nt "5p,3p", e.g. NEXTflex small RNA 4,4):
            # 5' ones cut first (cutadapt -u), 3' ones taken off with the adapter as N wildcards
            r5, r3 = (int(x) for x in (r.get("random_nt") or "0,0").split(","))
            adarg = "" if ad == "none" else f"-a {'N' * r3}{ad}"
            if r5:
                adarg += f" -u {r5}"
            if q.timed(f"{q.BIN}/cutadapt -j {a.threads} {adarg} -q 20 --trim-n {lim} -o {trimmed} {fq} "
                       f"> {out}/cutadapt.log", os.path.join(d, f"count_{g}.log"), res, (ds, g, srr, "cutadapt")):
                sys.exit(f"{srr}: cutadapt failed")
            os.remove(fq)
            clean = os.path.join(tmp, "clean.fq.gz")
            if q.timed(f"{FULL}/bowtie2 -p {a.threads} --sensitive -x {ref}/contam -U {trimmed} --un-gz {clean} "
                       f"> /dev/null 2> {out}/bowtie2_contam.log", os.path.join(d, f"count_{g}.log"), res,
                       (ds, g, srr, "bowtie2_contam")):
                sys.exit(f"{srr}: contaminant alignment failed")
            os.remove(trimmed)
            t0 = time.time()
            norc = "--norc" if ribo else ""
            counts, mapped, frame, lens = count(
                f"{FULL}/bowtie2 -p {a.threads} --sensitive {norc} --no-unal -x {ref}/cds_tx -U {clean} "
                f"2> {out}/bowtie2_cds.log", cds, ribo)
            qc.update({"after_contam": sum(1 for _ in gzip.open(clean, "rt")) // 4, "mapped_mapq10": mapped,
                       "counted_cds": sum(counts.values()), "count_wall_s": round(time.time() - t0)})
            if ribo:
                tot = sum(frame.values()) or 1
                qc["frame_share"] = [round(frame[i] / tot, 3) for i in range(3)]
                qc["length_dist"] = {k: lens[k] for k in sorted(lens)}
            if ribo and (qc["counted_cds"] < 0.02 * n or qc["frame_share"][0] < 0.4):
                # not footprints as processed (random nucleotides, wrong adapter, strand): no counts, stop
                json.dump(qc, open(os.path.join(out, "qc.json"), "w"), indent=1)
                sys.exit(f"{g}: {qc['counted_cds']} of {n} reads in CDS, frames {qc['frame_share']}: check adapter / "
                         f"random_nt in te_manifest.tsv ({out}/cutadapt.log)")
            with open(os.path.join(out, "cds_counts.tsv"), "w") as fh:
                fh.write("gene\tcounts\n")
                for gene in sorted({v[0] for v in cds.values()}):
                    fh.write(f"{gene}\t{counts.get(gene, 0)}\n")
            json.dump(qc, open(os.path.join(out, "qc.json"), "w"), indent=1)
            shutil.rmtree(tmp, ignore_errors=True)
            q.log(f"{g} {r['assay']} {r['perturbation']}: {n} reads, {qc['after_contam']} after small-RNA filter, "
                  f"{mapped} mapped, {qc['counted_cds']} in CDS"
                  + (f", P-site frames {qc['frame_share']}" if ribo else ""), dlog)
        q.log(f"{ds}: done", dlog)


if __name__ == "__main__":
    main()
