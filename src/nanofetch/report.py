"""Offline gene-body coverage report."""

import os
import tempfile
from collections.abc import Sequence
from html import escape
from pathlib import Path

from .errors import NanoFetchError
from .models import Region
from .plot import _nice_ceiling
from .summary import GeneSummary

_STYLE = """
*{box-sizing:border-box}
body{margin:0;color:#153438;background:#f4f7f7;font:16px/1.4 system-ui,sans-serif}
main{width:min(1060px,94%);margin:32px auto;font-variant-numeric:tabular-nums}
header,summary{display:flex;align-items:center;justify-content:space-between;gap:14px}
header{margin-bottom:20px;color:#466568}
h1{font-size:26px;margin:0;color:#153438}
details{background:white;border:1px solid #d5e1e0;border-radius:12px;margin:12px 0;overflow:hidden}
summary{display:grid;grid-template-columns:1.55fr repeat(5,1fr);padding:18px 24px;cursor:pointer}
summary::-webkit-details-marker{display:none}
summary:hover,summary:focus-visible{background:#edf8f6}
b{font-size:21px;overflow-wrap:anywhere}
b::before{content:"＋";color:#087766;margin-right:8px}
[open] b::before{content:"−"}
span{text-align:right;font-size:18px;font-weight:600}
small{display:block;color:#526b70;font-size:13px;font-weight:400}
figure{margin:0 24px 16px;border-top:1px solid #e0e9e9;padding-top:12px}
figcaption{font-size:14px;overflow-wrap:anywhere}
svg{display:block;width:100%;height:auto}
@media(max-width:750px){
main{margin:16px auto}summary{grid-template-columns:repeat(3,1fr);padding:14px;gap:10px}
span{text-align:left;font-size:16px}figure{margin:0 12px 14px}h1{font-size:21px}
}
@media print{body{background:white}details{break-inside:avoid}}
"""


def _chart(region: Region, depths: Sequence[float]) -> str:
    location = f"{escape(region.contig)}:{region.start + 1:,}–{region.end:,}"
    scale = _nice_ceiling(max(depths))
    steps = " ".join(
        f"V{135 - 120 * depth / scale:.2f} H{(i + 1) * 900 / len(depths):.2f}"
        for i, depth in enumerate(depths)
    )
    return f"""<figure><figcaption>{location}</figcaption>
<svg viewBox="0 0 960 150" role="img" aria-label="Mean depth per bin, {location}">
<g transform="translate(52 0)">
<path d="M0 15H900 M0 75H900 M0 135H900" stroke="#d8e4e3"/>
<g fill="#49676b" font-size="15" text-anchor="end">
<text x="-8" y="20">{scale:g}×</text><text x="-8" y="80">{scale / 2:g}×</text>
<text x="-8" y="140">0×</text></g>
<path d="M0 135 {steps} V135" fill="#b9e8df" stroke="#007d70" stroke-width="2"/>
</g></svg></figure>"""


def _fraction(gene: GeneSummary, count: int) -> str:
    value = gene.covered_percent(count)
    if 0 < value < 0.05:
        return "&lt;0.1%"
    if 99.95 <= value < 100:
        return "&gt;99.9%"
    return f"{value:.1f}%"


def _gene_row(gene: GeneSummary, expanded: bool) -> str:
    metrics = [
        ("Alignments", f"{gene.alignments:,}"),
        (
            "Mean depth",
            "&lt;0.01×" if 0 < gene.mean_depth < 0.005 else f"{gene.mean_depth:.2f}×",
        ),
        ("≥1×", _fraction(gene, gene.covered_1x)),
        ("≥10×", _fraction(gene, gene.covered_10x)),
        ("≥30×", _fraction(gene, gene.covered_30x)),
    ]
    cells = "".join(
        f"<span><small>{label}</small>{value}</span>" for label, value in metrics
    )
    charts = "".join(
        _chart(region, depths) for region, depths in zip(gene.regions, gene.depth_bins)
    )
    return (
        f"<details{' open' if expanded else ''}>"
        f"<summary><b>{escape(gene.symbol)}</b>{cells}</summary>{charts}</details>"
    )


def render_report(summaries: Sequence[GeneSummary], assembly: str) -> str:
    rows = "".join(_gene_row(gene, len(summaries) <= 3) for gene in summaries)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Gene coverage</title><style>{_STYLE}</style></head>
<body><main><header><h1>Gene coverage</h1>{escape(assembly)}</header>
{rows}</main></body></html>
"""


def write_report(
    path: Path, summaries: Sequence[GeneSummary], assembly: str, force: bool = False
) -> None:
    if path.exists() and not force:
        raise NanoFetchError(
            f"Report already exists: {path}. Use --force to replace it."
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(render_report(summaries, assembly))
        os.replace(name, path)
    except Exception:
        Path(name).unlink(missing_ok=True)
        raise
