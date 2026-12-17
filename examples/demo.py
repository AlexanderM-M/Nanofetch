"""Generate an indexed synthetic BAM for the README example."""

import argparse
import random
from pathlib import Path

import pysam

from nanofetch.annotations import resolve_gene
from nanofetch.assemblies import CHROMOSOME_LENGTHS


def make_bam(path: Path) -> None:
    if path.exists() or Path(f"{path}.bai").exists():
        raise FileExistsError(f"Choose a new BAM path: {path}")
    rng = random.Random(7)
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr7", "LN": CHROMOSOME_LENGTHS["grch38"]["7"]}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for symbol, count in (("EGFR", 480), ("MET", 160)):
            gene = resolve_gene(symbol, "grch38")[0]
            start = gene.start - 1
            span = gene.end - start
            positions = [rng.randrange(start - 7000, gene.end) for _ in range(count)]
            if symbol == "EGFR":
                positions.extend(
                    int(rng.gauss(start + span * 0.55, span * 0.08)) for _ in range(120)
                )
            for i, position in enumerate(sorted(positions)):
                record = pysam.AlignedSegment(bam.header)
                record.query_name = f"{symbol}-{i}"
                length = rng.randint(7000, 17000)
                record.query_sequence = ("ACGT" * (1 + length // 4))[:length]
                record.reference_id = 0
                record.reference_start = position
                record.mapping_quality = 60
                record.cigar = ((0, length),)
                bam.write(record)
    pysam.index(str(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", type=Path)
    make_bam(parser.parse_args().bam)
