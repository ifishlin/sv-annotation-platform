#!/usr/bin/env python3
"""Build the gene track igv-reports draws, from UCSC refGene.

Run it with pysam available; nothing else needs it, so borrow it for the one
run rather than adding it to the site's dependencies:

    uv run --with pysam scripts/make_refgene.py annotations/refgene.hg19.txt.gz

A hosted genome id looks like it makes this unnecessary — igv.js ships hg19 with
a "Refseq All" track and igv-reports embeds a slice of it in every report. That
slice was empty in every report this project has ever produced. The hosted track
is UCSC's ncbiRefSeq.txt.gz, whose chromosome column says "chr9", while the
callset and the alignments say "9", so the slice matches nothing and gets
embedded as a 20-byte empty gzip. No error, no warning, just a blank panel.

So: strip the prefix, keep the columns igv.js reads, sort and index. The
resulting track is embedded in each report and needs no network at view time —
which the hosted one does, and every render re-downloaded 20 MB from UCSC to
find nothing.

Set SV_REFGENE to the result.
"""

import argparse
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

UCSC_REFGENE = ("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/"
                "refGene.txt.gz")
CONTIG = re.compile(r"^([0-9]{1,2}|X|Y|M|MT)$")
CHROM_COLUMN = 2  # refGene: bin, name, chrom, strand, txStart, txEnd, ...


def download(url, destination):
    """Fetch it, preferring curl.

    Python's urllib trusts its own certificate bundle rather than the machine's,
    so behind a TLS-inspecting proxy it fails with CERTIFICATE_VERIFY_FAILED
    while every other tool on the box is fine.
    """
    print(f"downloading {url}", file=sys.stderr)
    curl = shutil.which("curl")
    if curl:
        subprocess.run([curl, "-fSL", "--retry", "3", "-o", str(destination), url],
                       check=True)
        return destination

    with urllib.request.urlopen(url) as response, open(destination, "wb") as out:
        while chunk := response.read(1 << 20):
            out.write(chunk)
    return destination


def reshape(source, destination):
    import pysam  # noqa: PLC0415  — only this script needs it

    rows = []
    with gzip.open(source, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= CHROM_COLUMN:
                continue
            chrom = fields[CHROM_COLUMN]
            fields[CHROM_COLUMN] = chrom[3:] if chrom.startswith("chr") else chrom
            if not CONTIG.match(fields[CHROM_COLUMN]):
                continue  # scaffolds and patches: nothing is called on them
            rows.append(fields)

    rows.sort(key=lambda f: (f[CHROM_COLUMN], int(f[4]), int(f[5])))

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as plain:
        for fields in rows:
            plain.write("\t".join(fields) + "\n")
        plain_path = plain.name

    pysam.tabix_compress(plain_path, str(destination), force=True)
    # 0-based column indices — pysam differs from the tabix command line here,
    # where they start at 1. refGene is bin, name, chrom, strand, txStart,
    # txEnd, so chrom/txStart/txEnd are 2, 4, 5; the positions themselves are
    # 0-based, as UCSC writes them.
    pysam.tabix_index(str(destination), seq_col=2, start_col=4, end_col=5,
                      zerobased=True, force=True)
    Path(plain_path).unlink()

    genes = len({f[12] for f in rows if len(f) > 12})
    print(f"wrote {len(rows)} transcripts over {genes} genes to {destination} "
          f"({destination.stat().st_size / 1e6:.0f} MB)", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", nargs="?",
                        default="annotations/refgene.hg19.txt.gz",
                        help="output .txt.gz (indexed alongside)")
    parser.add_argument("--source", help="UCSC refGene table; downloaded if omitted")
    opts = parser.parse_args()

    with tempfile.TemporaryDirectory() as scratch:
        source = Path(opts.source) if opts.source else download(
            UCSC_REFGENE, Path(scratch) / "refGene.txt.gz")
        reshape(source, opts.destination)


if __name__ == "__main__":
    main()
