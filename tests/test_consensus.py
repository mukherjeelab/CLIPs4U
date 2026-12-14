"""Consensus of PARalyzer and PCLIPtools clusters (Phase 5.4)."""

import csv
import os
import subprocess
import sys

from conftest import REPO

sys.path.insert(0, os.path.join(REPO, "workflow", "scripts"))
import consensus_clusters as cc  # noqa: E402


def _row(cid, chrom, start, end, strand, reads=10, cs=1.0, gene="G"):
    return {"chromosome": chrom, "start": str(start), "end": str(end), "strand": strand, "ClusterID": cid,
            "ReadCount": str(reads), "conversion_specificity": str(cs), "gene_id": gene, "gene_type": "protein_coding",
            "gene_name": gene, "mRNA_region": "threeUTRs", "repeat_type": ""}


def _stat(name, t2c, fdr):
    return {"group_name": name, "count_T2C": str(t2c), "count_nonT2C": "1", "total_coverage": "100",
            "pois_test": str(fdr / 2), "FDR": str(fdr)}


PAR = [_row("G1.1", "chr1", 100, 130, "+", reads=50, gene="A"),
       _row("G2.1", "chr1", 500, 520, "+"),
       _row("G3.1", "chr1", 100, 130, "-")]
PCL = [_row("forward_rg_1", "chr1", 120, 169, "+", gene="B"),
       _row("forward_rg_2", "chr1", 170, 200, "+", gene="B"),  # chained via nothing: separate
       _row("reverse_rg_1", "chr1", 131, 150, "-")]              # adjacent, not overlapping
STATS = [_stat("forward_rg_1", 5, 0.01), _stat("forward_rg_2", 3, 0.04), _stat("reverse_rg_1", 2, 0.03)]


def test_consensus_components():
    rows = cc.consensus(PAR, PCL, STATS)
    by = {(r["chromosome"], r["start"], r["strand"]): r for r in rows}
    both = by[("chr1", 100, "+")]
    assert both["called_by"] == "both" and both["end"] == 169
    assert both["paralyzer_ids"] == "G1.1" and both["pcliptools_ids"] == "forward_rg_1"
    assert both["gene_name"] == "A"  # annotation from PARalyzer
    assert both["pcliptools_FDR"] == "0.01" and both["pcliptools_count_T2C"] == 5
    assert by[("chr1", 170, "+")]["called_by"] == "pcliptools"
    assert by[("chr1", 170, "+")]["gene_name"] == "B"
    assert by[("chr1", 500, "+")]["called_by"] == "paralyzer"
    assert by[("chr1", 100, "-")]["called_by"] == "paralyzer"  # strand-specific, 131 > 130
    assert by[("chr1", 131, "-")]["called_by"] == "pcliptools"
    assert [r["consensus_id"] for r in rows] == [f"C{i}" for i in range(1, 6)]


def test_consensus_chain():
    """A PCLIPtools window bridging two PARalyzer clusters joins them."""
    par = [_row("G1.1", "chr2", 10, 40, "+"), _row("G1.2", "chr2", 60, 90, "+")]
    pcl = [_row("forward_rg_1", "chr2", 35, 65, "+")]
    rows = cc.consensus(par, pcl, [_stat("forward_rg_1", 4, 0.001)])
    assert len(rows) == 1 and rows[0]["n_paralyzer"] == 2 and (rows[0]["start"], rows[0]["end"]) == (10, 90)
    assert rows[0]["paralyzer_read_count"] == 20


def _write(path, rows, delim="\t"):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter=delim)
        w.writeheader()
        w.writerows(rows)


def test_consensus_script(tmp_path):
    _write(tmp_path / "p.tsv", PAR)
    _write(tmp_path / "c.tsv", PCL)
    _write(tmp_path / "s.tsv", STATS)
    subprocess.run([sys.executable, os.path.join(REPO, "workflow", "scripts", "consensus_clusters.py"),
                    "--paralyzer", tmp_path / "p.tsv", "--pcliptools", tmp_path / "c.tsv",
                    "--pcliptools-stats", tmp_path / "s.tsv", "--out", tmp_path / "o.tsv", "--bed",
                    tmp_path / "o.bed"], check=True, capture_output=True)
    assert (tmp_path / "o.bed").read_text() == "chr1\t99\t169\tC1\t2\t+\n"
    with open(tmp_path / "o.tsv") as fh:
        assert len(list(csv.DictReader(fh, delimiter="\t"))) == 5
