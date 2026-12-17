"""Animate the demo extraction using its BAM coordinates, coverage and file counts."""

import subprocess
import sys
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam
from demo import make_bam

from nanofetch.annotations import resolve_gene
from nanofetch.summary import summarize_gene

DOCS = Path(__file__).resolve().parents[1] / "docs"
COMMAND = "nanofetch demo.bam EGFR MET --index --report genes.html"
COLORS = ("#6343d7", "#d34a26")
INK = "#191934"
MUTED = "#58607a"


def extract(folder):
    make_bam(folder / "demo.bam")
    subprocess.run([sys.executable, "-m", *COMMAND.split()], cwd=folder, check=True)
    if (folder / "genes.html").read_bytes() != (
        DOCS / "example-report.html"
    ).read_bytes():
        raise ValueError("The example report is out of date.")
    results = []
    for gene in ("EGFR", "MET"):
        with pysam.AlignmentFile(folder / f"{gene}.bam") as bam:
            contigs = dict(zip(bam.references, bam.lengths))
            summary = summarize_gene(
                bam, gene, resolve_gene(gene, "grch38"), contigs, plot_bins=240
            )
            results.append((summary, bam.count()))
    return contigs["chr7"], results


def label(x, y, value, size=20, color=INK, weight=400, anchor="start", mono=False):
    font = "DejaVu Sans Mono" if mono else "DejaVu Sans"
    return (
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" '
        f'font-family="{font}" font-size="{size}" font-weight="{weight}">'
        f"{escape(str(value))}</text>"
    )


def progress(t, start, duration):
    p = max(0, min(1, (t - start) / duration))
    return p * p * (3 - 2 * p)


def header(t):
    yield '<rect width="1120" height="610" fill="#f3f4fa" rx="20"/>'
    for i, (x, width, color) in enumerate(
        ((50, 24, COLORS[0]), (42, 35, COLORS[1]), (51, 18, COLORS[0]))
    ):
        yield (
            f'<rect x="{x}" y="{30 + 11 * i}" width="{width}" height="7" '
            f'rx="3.5" fill="{color}"/>'
        )
    yield label(91, 56, "NanoFetch", 32, weight=700)
    yield label(1074, 53, "GRCh38", 21, MUTED, 600, "end")
    yield '<rect x="42" y="83" width="1036" height="72" rx="13" fill="#211e39"/>'
    yield label(68, 128, "$", 26, "#b2a8ec", 700, mono=True)
    # Reveal the command, then trace each gene on the chromosome.
    visible = min(len(COMMAND), 18 + int(t * 24))
    used = 0
    for word in COMMAND.split():
        if used >= visible:
            break
        color = {"EGFR": "#beafff", "MET": "#ff9f79"}.get(word, "#fcfbff")
        yield label(100 + used * 16, 128, word[: visible - used], 26, color, mono=True)
        used += len(word) + 1
    if visible < len(COMMAND):
        yield f'<rect x="{100 + visible * 16}" y="104" width="3" height="29" fill="white"/>'
    if t >= 5.3:
        yield '<path d="M1017 119l9 9 18-21" fill="none" stroke="#90e4c2" stroke-width="5" stroke-linecap="round"/>'


def ruler(length):
    yield label(43, 230, "chr7", 21, weight=700)
    yield '<rect x="122" y="212" width="935" height="20" rx="10" fill="#d9dce9"/>'
    for mb in range(0, 160, 5):
        x = 122 + 935 * mb * 1_000_000 / length
        major = mb % 25 == 0
        if major:
            yield label(x, 195, f"{mb} Mb", 16, MUTED, anchor="middle")
        yield f'<path d="M{x} 212v{-10 if major else -5}" stroke="#9095af" stroke-width="1.5"/>'


def gene_panel(index, gene, count, length, t):
    color = COLORS[index]
    (region,) = gene.regions
    (depths,) = gene.depth_bins
    x = 42 + 530 * index
    center = 122 + 935 * (region.start + region.end) / (2 * length)
    target = x + 253
    pos = progress(t, 0.25 + 0.35 * index, 0.45)
    yield f'<g opacity="{pos}">'
    yield f'<rect x="{center - 7}" y="208" width="14" height="28" rx="4" fill="{color}"/>'
    yield (
        f'<path d="M{center} 236 C{center} 264 {target} 244 {target} 277" '
        f'stroke="{color}" stroke-width="2.5" fill="none"/>'
    )
    yield "</g>"
    yield f'<g transform="translate({x} 276)">'
    yield '<rect width="506" height="300" fill="white" rx="16" stroke="#dfe1ee"/>'
    yield f'<circle cx="253" cy="0" r="5" fill="{color}" opacity="{pos}"/>'
    yield label(24, 48, gene.symbol, 32, color, 700)
    # Use a shared vertical scale to make the two profiles comparable.
    for depth in (0, 40, 80):
        y = 193 - depth * 1.5
        yield label(61, y + 5, f"{depth}×", 16, MUTED, anchor="end")
        yield f'<path d="M72 {y}h410" stroke="#e6e8f0" stroke-width="1.5"/>'
    yield label(72, 218, f"{region.start + 1:,}", 16, MUTED)
    yield label(482, 218, f"{region.end:,}", 16, MUTED, anchor="end")
    yield '<path d="M24 238h458" stroke="#e6e8f0"/>'
    amount = progress(t, 1.7 + index * 1.25, 2.15)
    if amount:
        n = round(amount * len(depths))
        path = "M72 193 " + " ".join(
            f"V{193 - d * 1.5:.2f}H{72 + (i + 1) * 410 / len(depths):.2f}"
            for i, d in enumerate(depths[:n])
        )
        yield (
            f'<linearGradient id="depth{index}" x2="0" y2="1">'
            f'<stop stop-color="{color}" stop-opacity=".46"/>'
            f'<stop offset="1" stop-color="{color}" stop-opacity=".07"/></linearGradient>'
        )
        yield f'<path d="{path}V193Z" fill="url(#depth{index})"/>'
        yield f'<path d="{path}" fill="none" stroke="{color}" stroke-width="2.6"/>'
        if 0 < n < len(depths):
            edge = 72 + 410 * n / len(depths)
            yield f'<path d="M{edge} 73V193" stroke="{color}" stroke-opacity=".5"/>'
            yield f'<circle cx="{edge}" cy="{193 - depths[n - 1] * 1.5}" r="5" fill="{color}"/>'
    if amount == 1:
        yield label(482, 45, f"{gene.mean_depth:.2f}× mean depth", 20, INK, 600, "end")
        yield (
            f'<path d="M25 260h13l6 6v16H25Z M38 260v7h6" stroke="{color}" '
            'stroke-width="2" fill="none" stroke-linejoin="round"/>'
        )
        yield label(56, 278, f"{gene.symbol}.bam", 20, weight=700, mono=True)
        yield label(482, 278, f"{count:,} alignments", 19, MUTED, anchor="end")
    yield "</g>"


def render(length, results, t):
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="610">']
    parts.extend(header(t))
    parts.extend(ruler(length))
    for index, (gene, count) in enumerate(results):
        parts.extend(gene_panel(index, gene, count, length, t))
    return "".join(parts) + "</svg>"


def record(folder):
    length, results = extract(folder)
    animation = ["convert", "-limit", "thread", "2", "-loop", "0"]
    # Leave the finished plot visible on both sides of the loop.
    frames = [(5.5, 125)] + [(i / 16, 6) for i in range(86)] + [(5.5, 240)]
    for number, (t, delay) in enumerate(frames):
        frame = folder / f"{number}.png"
        subprocess.run(
            ["rsvg-convert", "-o", str(frame)],
            input=render(length, results, t).encode(),
            check=True,
        )
        animation.extend(["-delay", str(delay), str(frame)])
    subprocess.run(
        [
            *animation,
            "+dither",
            "-remap",
            str(folder / "0.png"),
            "-layers",
            "Optimize",
            str(DOCS / "demo.gif"),
        ],
        check=True,
    )


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        record(Path(directory))
