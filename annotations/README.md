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

## igv-reports' gene track (optional)

Only needed when `GENOME` is unset: a hosted genome id brings its own RefSeq
track, and igv-reports embeds it in the report, so passing this as well draws
the same genes twice.

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz
gunzip -c refGene.txt.gz | sort -k3,3 -k5,5n | bgzip > refGene.hg19.txt.gz
tabix -s 3 -b 5 -e 6 -0 refGene.hg19.txt.gz
```

Point `SV_REFGENE` at the result.
