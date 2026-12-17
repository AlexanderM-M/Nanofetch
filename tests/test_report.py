import csv
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pysam
import pytest

from nanofetch.annotations import resolve_gene
from nanofetch.cli import run
from nanofetch.errors import NanoFetchError
from nanofetch.report import render_report
from nanofetch.summary import summarize_gene

ROOT = Path(__file__).resolve().parents[1]


def test_demo_matches_readme_and_report(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    run_path(str(ROOT / "examples/demo.py"))["make_bam"](Path("demo.bam"))
    assert run(["demo.bam", "EGFR", "MET", "--index", "--report", "genes.html"]) == 0
    captured = capsys.readouterr()
    assert captured.err + captured.out in (ROOT / "README.md").read_text(
        encoding="utf-8"
    )
    html = Path("genes.html").read_text(encoding="utf-8")
    assert html == (ROOT / "docs/example-report.html").read_text(encoding="utf-8")
    for symbol in ("EGFR", "MET"):
        with pysam.AlignmentFile(f"{symbol}.bam") as bam:
            assert bam.has_index()
            assert f"<small>Alignments</small>{bam.count()}" in html
    assert html.count("<svg ") == 2
    assert "demo.bam" not in html and "<script" not in html


def test_combined_report_and_tsv_match(grch38_bam, tmp_path):
    report = tmp_path / "qc" / "report.html"
    summary = tmp_path / "genes.tsv"
    assert (
        run(
            [
                str(grch38_bam),
                "EGFR",
                "MET",
                "--include-secondary",
                "--combined",
                str(tmp_path / "both.bam"),
                "--report",
                str(report),
                "--summary",
                str(summary),
            ]
        )
        == 0
    )
    with summary.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["alignments"] for row in rows] == ["2", "0"]
    html = report.read_text(encoding="utf-8")
    for row, section in zip(rows, html.split("<details")[1:]):
        assert row["gene"] in section
        assert f"<small>Alignments</small>{row['alignments']}" in section
        assert f"{float(row['covered_1x_pct']):.1f}%" in section


@pytest.mark.parametrize("ext,extra", [("txt", []), ("html", ["--dry-run"])])
def test_bad_report_request_writes_nothing(grch38_bam, tmp_path, ext, extra):
    with pytest.raises(NanoFetchError, match="--report"):
        run(
            [
                str(grch38_bam),
                "EGFR",
                "--output-dir",
                str(tmp_path),
                "--report",
                str(tmp_path / f"report.{ext}"),
                *extra,
            ]
        )
    assert not (tmp_path / "EGFR.bam").exists()


def test_report_conflicts_before_extraction(grch38_bam, tmp_path):
    path = tmp_path / "report.html"
    path.write_text("original")
    args = [
        str(grch38_bam),
        "EGFR",
        "--output-dir",
        str(tmp_path),
        "--report",
        str(path),
    ]
    with pytest.raises(NanoFetchError, match="already exists"):
        run(args)
    with pytest.raises(NanoFetchError, match="conflict"):
        run(args + ["--manifest", str(path), "--force"])
    assert path.read_text() == "original"
    assert not (tmp_path / "EGFR.bam").exists()
    assert run(args + ["--force"]) == 0
    assert path.read_text(encoding="utf-8").startswith("<!doctype html>")


def test_gene_depth_bins_and_escaping(grch38_bam):
    with pysam.AlignmentFile(grch38_bam) as bam:
        gene = summarize_gene(
            bam,
            "EGFR",
            resolve_gene("EGFR", "grch38"),
            dict(zip(bam.references, bam.lengths)),
            plot_bins=17,
        )
    (bins,) = gene.depth_bins
    assert len(bins) == 17
    assert bins[0] * (gene.bases // 17) == pytest.approx(100)
    assert sum(bins[1:]) == 0
    html = render_report([replace(gene, symbol="A<&>")], "GRCh38")
    assert "A&lt;&amp;&gt;" in html


def test_cram_report_distinguishes_sparse_from_zero_depth(grch38_bam, tmp_path):
    cram = tmp_path / "demo.cram"
    with pysam.AlignmentFile(grch38_bam, "rb") as source, pysam.AlignmentFile(
        cram, "wc", header=source.header, format_options=[b"no_ref=1"]
    ) as output:
        for record in source:
            output.write(record)
    pysam.index(str(cram))
    path = tmp_path / "report.html"
    assert (
        run(
            [
                str(cram),
                "EGFR",
                "MET",
                "--report",
                str(path),
                "--output-dir",
                str(tmp_path),
            ]
        )
        == 0
    )
    html = path.read_text(encoding="utf-8")
    assert "&lt;0.01×" in html and ">0.00×" in html
