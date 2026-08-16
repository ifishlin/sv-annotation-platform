#!/usr/bin/env python3
"""Build the gene track samplot draws, from GENCODE.

Run it with pysam available; nothing else needs it, so borrow it for the one
run rather than adding it to the site's dependencies:

    uv run --with pysam scripts/make_samplot_gff3.py annotations/samplot.grch37.gff3.gz

With no source given it downloads GENCODE release 19, the last one called
against GRCh37. Point --source at a file to use one you already have.

samplot's -T reader is stricter and blunter than GFF3 allows, and each of these
is a silent failure rather than an error:

* it looks up ``Name=`` on gene and transcript rows, which GENCODE does not
  write — any locus containing a gene dies with ``KeyError: 'Name'`` while empty
  loci render fine, so the track looks like it works;
* it splits the attribute column on whitespace, so one space shifts every field;
* it draws every transcript as its own labelled row, turning a gene with ten
  isoforms into ten overlapping labels;
* it matches contig names literally, so GENCODE's ``chr1`` finds nothing in a
  callset that calls it ``1``.

So: strip the prefix, keep one representative transcript per gene (APPRIS
principal where GENCODE marks one, otherwise the longest), name it after the
gene, and drop the row types samplot ignores. Compression and indexing go
through pysam's bundled htslib, so bgzip and tabix need not be installed.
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

GENCODE_GRCH37 = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
                  "release_19/gencode.v19.annotation.gff3.gz")
KEPT = ("gene", "transcript", "exon", "CDS")
CONTIG = re.compile(r"^([0-9]{1,2}|X|Y|M|MT)$")


def download(url, destination):
    """Fetch the annotation, preferring curl.

    Python's urllib carries its own idea of which certificates to trust, which
    is not the machine's; behind a TLS-inspecting proxy — the normal state of an
    institute network — it fails with CERTIFICATE_VERIFY_FAILED while every
    other tool on the machine is fine. curl uses the system store, so try it
    first and keep urllib for a machine that has no curl.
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
    print(f"  {destination.stat().st_size / 1e6:.0f} MB", file=sys.stderr)
    return destination


def attributes(field):
    return dict(kv.split("=", 1) for kv in field.rstrip(";").split(";") if "=" in kv)


def rows(path):
    """Annotation rows worth keeping, with the chr prefix stripped."""
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in KEPT:
                continue
            fields[0] = fields[0][3:] if fields[0].startswith("chr") else fields[0]
            if not CONTIG.match(fields[0]):
                continue  # scaffolds and patches: nothing is called on them
            yield fields


def representative_transcripts(source):
    """One transcript id per gene: APPRIS principal first, then the longest."""
    best = {}
    for fields in rows(source):
        if fields[2] != "transcript":
            continue
        info = attributes(fields[8])
        rank = (2 if "appris_principal" in fields[8] else 0) \
            + (1 if "tag=basic" in fields[8] else 0)
        # The id breaks ties, so the choice does not depend on the order the
        # rows happen to arrive in — a sorted GENCODE and an unsorted one must
        # give the same track.
        key = (rank, int(fields[4]) - int(fields[3]), info.get("ID", ""))
        gene = info.get("Parent")
        if gene not in best or key > best[gene]:
            best[gene] = key
    return {key[2] for key in best.values()}, len(best)


def reshape(source, destination):
    import pysam  # noqa: PLC0415  — only this script needs it

    keep, genes = representative_transcripts(source)
    print(f"{genes} genes -> {len(keep)} transcripts", file=sys.stderr)

    kept = []
    for fields in rows(source):
        info = attributes(fields[8])
        if fields[2] == "transcript" and info.get("ID") not in keep:
            continue
        if fields[2] in ("exon", "CDS") and info.get("Parent") not in keep:
            continue
        if fields[2] in ("gene", "transcript"):
            name = info.get("gene_name") or info.get("ID", "?")
            fields[8] = f"Name={name};{fields[8]}"
        kept.append(fields)

    # Tabix needs position order within each contig. The rest of the key only
    # settles rows that share a start, so that two runs over the same annotation
    # produce the same file byte for byte whatever order it arrived in.
    order = {kind: i for i, kind in enumerate(KEPT)}
    kept.sort(key=lambda f: (f[0], int(f[3]), -int(f[4]), order[f[2]], f[8]))

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".gff3", delete=False) as plain:
        for fields in kept:
            plain.write("\t".join(fields).replace(" ", "_") + "\n")
        plain_path = plain.name

    pysam.tabix_compress(plain_path, str(destination), force=True)
    pysam.tabix_index(str(destination), preset="gff", force=True)
    Path(plain_path).unlink()
    print(f"wrote {len(kept)} rows to {destination} "
          f"({destination.stat().st_size / 1e6:.0f} MB)", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", nargs="?",
                        default="annotations/samplot.grch37.gff3.gz",
                        help="output .gff3.gz (indexed alongside)")
    parser.add_argument("--source", help="GENCODE GFF3; downloaded if omitted")
    opts = parser.parse_args()

    with tempfile.TemporaryDirectory() as scratch:
        source = Path(opts.source) if opts.source else download(
            GENCODE_GRCH37, Path(scratch) / "gencode.gff3.gz")
        reshape(source, opts.destination)


if __name__ == "__main__":
    main()
