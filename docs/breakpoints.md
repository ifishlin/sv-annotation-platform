# Deciding what a plot shows

A structural variant is judged at its breakpoints, and samplot has to be told
where they are. For most variants the record says. For a good many it does not,
and this is what the platform does about it.

## Why it matters

samplot draws a read pair as a line joining its two reads, and it skips any pair
with one read outside the window:

```python
if len(pair) != 2:
    continue        # samplot.py, sample_normal()
```

The pairs that evidence an inversion or a breakend are, by their nature, at
opposite ends of it. Given one window around one breakpoint, samplot draws
coverage and nothing else — which is what an annotator was being asked to judge
from, on a variant like this one:

```
cue_8984   INV   7:70,426,284   end 70,426,285   SVLEN 1
```

The record describes a 1 bp event. The reads say otherwise: the odd pairs around
that position have their mates 12.7 kb away, and drawn as two windows the plot
is unambiguous — a dense band of same-facing pairs spanning the inversion, and
samplot's own title reading `12.65 kb INV`.

Roughly a third of the variants in a plan drawn from this callset name only one
end.

## The decision

The left point is always the record's `start`. The right point, and whether
there is one at all:

```
0. window = min(max(500, end − start), 5000)
   For an insertion the span is |SVLEN|, since it occupies no reference bases.

1. BND?
   right = the position in the ALT notation, N]1:16408899] → 1:16,408,899
   → two panels

2. end − start > 2 × window?
   right = the record's end
   → two panels

3. INS?
   → one panel. See below.

4. Otherwise ask the alignments (DEL, DUP, INV recorded as a single base).
   Collect reads within 600 bp of start, pooled across every sample of the
   variant, and keep the abnormal ones: facing the same way, facing outward,
   an insert over 2,400 bp, or a mate on another contig. Bucket their mates by
   kilobase and take the largest cluster.

   Accept it only if all of:
     · at least 5 reads support it
     · it is on the same contig as start
     · it is more than 1,200 bp away  (nearer is the same breakpoint again)
     · it is less than 5 Mb away      (further is a repeat, not a breakpoint)
   → two panels, right = the cluster's median

   Otherwise one panel.
```

## Why insertions are excluded

An insertion is sequence that is not in the reference at that position, so it
has no far end to find. Looking anyway finds one, and it is wrong: inserted
sequence is often a transposon, and the reads covering it map to the relatives
of that transposon elsewhere in the genome.

```
manta_139975   INS   13:87,392,946   SVLEN 294
inferred far breakpoint: 7:44,495,373
```

Chromosome 7 is where that sequence lives in the reference. It is not where this
variant ends, and a plot split across the two would show the annotator a region
with nothing to do with the variant.

## Why the answer is decided once per variant

The search only succeeds in a sample that carries the variant — the reads it
looks for are the ones a carrier has. Asked per sample, it therefore framed
carriers in split view and everybody else in a single window:

| Sample | Genotype | What was drawn |
|---|---|---|
| R_0204_0205_M | carrier | two panels, `7.55 kb DEL` |
| R_0064_0065_I | not a carrier | one panel, `1.0 bp DEL` |
| R_0250_0251_M | not a carrier | one panel, `1.0 bp DEL` |
| R_0243_0243_S | not a carrier | one panel, `1.0 bp DEL` |

The layout announced the answer before the annotator had looked at anything, and
answers collected that way measure who can read a layout rather than who can
read a plot.

So the far breakpoint is worked out once per variant, before any rendering,
written to `plans/<plan_id>/mate_loci.json`, and every sample of that variant is
drawn the same way. What differs between them is what is in the picture:
coverage halving across the deletion in the carrier, flat in the others.

Every sample is pooled into the one search rather than asked in turn. Asking in
turn answers from whichever came first, and a carrier holding only three
supporting reads falls under the threshold alone where three carriers together
clear it. Nothing in the code consults the genotype to arrange this: the
carriers are where the evidence is, and pooling finds it without needing to know
which they are.

## What this rejects

From two plans of thirty variants each, the rules above threw out seven
inferences:

```
3:114,022,351   looked like   8:131,018,674       another chromosome
4:49,135,282    looked like   hs37d5:29,379,684   another chromosome
18:29,540,523   looked like   4:159,667,784       another chromosome
18:77,280,243   looked like   2:33,141,468        another chromosome
14:106,094,413  looked like   2:33,141,317        another chromosome
```

`hs37d5` is GRCh37's decoy, there to absorb reads that belong nowhere — a
cluster pointing at it is a proof that those reads are not evidence. And
`2:33,141,3xx` catching the mates of two unrelated variants is what a repeat
looks like from here.

## The command

Two panels need the chromosome given twice, and a type:

```bash
samplot plot -n R_0204_0205_M -b R_0204_0205_M.bam -o out.png \
    -t DEL \
    -c 1 -s 36705364 -e 36705365 \
    -c 1 -s 36712912 -e 36712913 \
    -w 500
```

Two traps, both silent:

* samplot counts intervals by how many times `-c` appears. Give it once with two
  `-s`/`-e` pairs and the second coordinate is ignored, leaving a single-window
  plot that looks perfectly normal.
* `-w` is only honoured when `-t` is given. Without a type samplot draws exactly
  the interval it was handed — for a breakpoint that is one base, and the plot
  comes out empty.

Each interval is opened by `-w` on both sides, so the above draws
36,704,864–36,705,864 and 36,712,413–36,713,413, with the 7 kb between them left
out. Pairs spanning the two are drawn across the gap.

## Where the code is

| | |
|---|---|
| `flask/utils.py` | `samplot_intervals`, `infer_mate_locus`, `run_samplot` |
| `scripts/pregenerate.py` | `decide_mate_loci` — once per variant, before rendering |
| `flask/config.py` | `SAMPLOT_MAX_SPAN`, `SAMPLOT_Z` |
| `plans/<plan_id>/mate_loci.json` | what was decided, per variant |
