# Annotation tracks

Reference data — large, public and re-downloadable, so none of it is in git.

## samplot's gene track (required for `-T`)

```bash
uv run --with pysam scripts/make_samplot_gff3.py annotations/samplot.grch37.gff3.gz
```

That is the whole thing: it downloads GENCODE release 19 (the last one called
against GRCh37), reshapes it into what samplot can actually draw, compresses and
indexes it. `--source` uses a copy you already have instead of downloading.

pysam is borrowed for the run rather than added to the site's dependencies — it
is the only thing here that needs it, and its bundled htslib means `bgzip` and
`tabix` need not be installed at all. The script's docstring explains what has
to be changed about GENCODE and why each of those failures is silent.

Point `TRANSCRIPTS` (or `SV_TRANSCRIPTS`) at the result. ~17 MB, one transcript
for each of 57,820 genes.

## igv-reports' gene track (required for genes in the browser panel)

```bash
uv run --with pysam scripts/make_refgene.py annotations/refgene.hg19.txt.gz
```

The same shape of problem as above, one layer later. Passing `--genome hg19`
makes igv-reports fetch igv.org's description of hg19 and add the tracks it
declares, one of which is UCSC's ncbiRefSeq. It queries that by both `2` and
`chr2`, so it finds the genes — and writes the rows through unchanged, keeping
`chr2`, which igv.js cannot place when the reference slice and the VCF both say
`2`. The result is a track that is present, labelled, and empty at every locus.

So the reference is named by file instead (`SV_TWOBIT`, `SV_IDEOGRAM`), which
brings no tracks with it, and this is the only gene track a report gets. Without
it there are none. Rendering also stops re-downloading a 20 MB table per report
to find nothing, which was a third of the time it took.

Point `SV_REFGENE` at the result (~4 MB, 78,106 transcripts over 28,237 genes).
