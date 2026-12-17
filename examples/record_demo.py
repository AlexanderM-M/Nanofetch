"""Render actual NanoFetch output and the matching report as a terminal GIF."""

import subprocess
import sys
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory

from demo import make_bam

DOCS = Path(__file__).resolve().parents[1] / "docs"
COMMANDS = (
    "nanofetch demo.bam EGFR MET --dry-run",
    "nanofetch demo.bam EGFR MET --index --report genes.html",
)


def render(lines, typing):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="694">',
        '<rect width="1080" height="694" rx="18" fill="#102535"/>',
        '<path d="M0 74H1080" stroke="#315064"/>',
        '<g font-family="DejaVu Sans Mono,monospace" font-size="26" fill="#e1edf4">',
        '<text x="44" y="48" fill="#74e0ce" font-weight="bold">›_  NanoFetch</text>',
        '<text x="1036" y="48" text-anchor="end" font-size="21" fill="#a5bbcc">demo.bam</text>',
    ]
    for n, line in enumerate(lines):
        color = "#7bddbc" if line.startswith("Wrote") else "#e1edf4"
        if line.startswith("$"):
            color = "#ffffff"
        if "\t" in line:
            gene, region, bam = line.split("\t")
            line = f"{gene:<8}{region:<27}{bam}"
        text = escape(line).replace(" ", "&#160;")
        if typing and n == len(lines) - 1:
            text += '<tspan fill="#74e0ce">▌</tspan>'
        svg.append(f'<text x="44" y="{132 + n * 46}" fill="{color}">{text}</text>')
    return "".join(svg) + "</g></svg>"


def record(folder):
    make_bam(folder / "demo.bam")
    lines = []
    animation = ["convert", "-loop", "0"]

    def frame(content, delay, typing=False):
        name = folder / f"{len(animation)}.png"
        subprocess.run(
            ["rsvg-convert", "-o", str(name)],
            input=render(content, typing).encode(),
            check=True,
        )
        animation.extend(["-delay", str(delay), str(name)])

    for command in COMMANDS:
        result = subprocess.run(
            [sys.executable, "-m", *command.split()],
            cwd=folder,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=True,
        )
        for end in range(0, len(command), 2):
            frame([*lines, "$ " + command[:end]], 7, True)
        lines.append("$ " + command)
        frame(lines, 45)
        for line in result.stdout.splitlines():
            lines.append(line)
            frame(lines, 20)
        frame(lines, 175)
        lines.append("")
    if (folder / "genes.html").read_bytes() != (
        DOCS / "example-report.html"
    ).read_bytes():
        raise ValueError("Refresh the example report and screenshot before recording.")
    animation.extend(["-delay", "400", str(DOCS / "example-report.png")])
    subprocess.run(
        [*animation, "-layers", "Optimize", str(DOCS / "demo.gif")], check=True
    )


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        record(Path(directory))
