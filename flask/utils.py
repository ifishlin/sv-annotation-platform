import json
import os
import random
import re
import subprocess
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor
import threading

import pandas as pd

from svdata import get_logger

logger = get_logger()

# Absolute: the app runs from flask/ and the scripts from the repo root, so a
# relative path put the scratch VCFs in two different places.
TEMP_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "temp")
#from flask import current_app

def available_samples(bam_dir):
    """Sample ids under bam_dir that have both a BAM and its index.

    A sample without an alignment cannot be plotted, so it must never reach the
    annotation queue.
    """
    found = set()
    if not os.path.isdir(bam_dir):
        logger.warning(f"BAM_DIR does not exist: {bam_dir}")
        return found

    for sample_id in os.listdir(bam_dir):
        bam = os.path.join(bam_dir, sample_id, f"{sample_id}.bam")
        if os.path.exists(bam) and os.path.exists(f"{bam}.bai"):
            found.add(sample_id)

    logger.info(f"found {len(found)} samples with an indexed BAM in {bam_dir}")
    return found


def samplot_extent(sv_type, start, end, svlen=None):
    """The interval to draw, and how much context to draw around it.

    An insertion occupies no reference bases, so its start and end are two bases
    apart however long the inserted sequence is — and samplot titles the plot
    from that span, announcing a 315bp insertion as "2.0 bp INS". Drawing it at
    the length of what was inserted is the reading an annotator expects.

    The window then scales with the event: 500bp of context suits a small
    indel and tells you nothing about a 15kb deletion.
    """
    span = max(int(end) - int(start), 0)
    if sv_type == "INS" and svlen:
        span = max(span, abs(int(svlen)))
        end = int(start) + span
    window = int(min(max(500, span), 5000))
    return int(start), int(end), window


def run_samplot(app, sample_id, samplot_path, sv_type, intervals, svlen=None):
    """Draw one row. `intervals` is [(contig, start, end)] or two of them.

    Two intervals put samplot in split view, one panel per breakpoint, with the
    pairs that span them drawn across the gap. That is the only way those pairs
    are drawn at all: samplot plots a pair by joining its two reads, so it skips
    any pair with one read outside the window (`if len(pair) != 2: continue`),
    and the reads that evidence an inversion or a breakend are by their nature
    at opposite ends of it. A single window around one breakpoint shows coverage
    and nothing else, which is what an annotator was being asked to judge from.
    """
    BAM_DIR = app.config['BAM_DIR']
    SAMPLOT_BIN = app.config['SAMPLOT_BIN']
    bam_file = f"{BAM_DIR}/{sample_id}/{sample_id}.bam"

    windows = []
    cmd = [SAMPLOT_BIN, "plot", "-n", sample_id, "-b", bam_file,
           "-o", tmp_path := f"{samplot_path}.{os.getpid()}.{threading.get_ident()}.tmp.png"]
    for contig, start, end in intervals:
        # -s/-e are the variant's own coordinates; samplot draws the flanking
        # context itself via -w, so padding them here would misreport the extent.
        start, end, window = samplot_extent(sv_type, start, end, svlen)
        windows.append(window)
        # One -c per interval: samplot counts intervals by how many times the
        # chromosome is given, and silently ignores the extra coordinates
        # without it.
        cmd += ["-c", str(contig), "-s", str(start), "-e", str(end)]

    cmd += [
        "-w", str(max(windows)),
        # How far an insert size must sit from the mean before samplot draws the
        # pair. The default of 4 stdevs shows almost nothing for insertions,
        # whose signal is a handful of shortened pairs and split reads.
        "-z", str(app.config.get("SAMPLOT_Z", 2)),
    ]

    # -w is only honoured when a type is given: without one, samplot draws
    # exactly the interval it was handed and ignores the window entirely.
    if sv_type:
        cmd += ["-t", sv_type]

    transcripts = app.config.get("TRANSCRIPTS", "")
    if transcripts and os.path.exists(transcripts):
        cmd += ["-T", transcripts, "--transcript_filename", "genes"]
    elif transcripts:
        logger.warning(f"TRANSCRIPTS not found at {transcripts}; drawing without genes")

    logger.info(" ".join(cmd))

    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        # Publish atomically so a request can never read a half-written image.
        os.replace(tmp_path, samplot_path)
        return result.stdout
    except subprocess.CalledProcessError as e:
        logger.error(f"samplot failed for {sample_id}: {e.stderr}")
        return f"Error: {e.stderr}"
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)


def report_paths(vars_report_dir, variant_id, sample_id, side=""):
    """Where the samplot image and igv report for one variant x sample live.

    `side` names an additional view of the same row — "mate" for the far end of a
    breakend, which lives in its own files because it is a different locus.
    """
    composite_id = f"{variant_id}__{sample_id}"
    suffix = f"_{side}" if side else ""
    return (
        f"{vars_report_dir}/samplot/{sample_id}/samplot_{composite_id}{suffix}.png",
        f"{vars_report_dir}/igv/{sample_id}/report_{composite_id}{suffix}.html",
    )


# A breakend's ALT names the other side: N[7:110220755[ or [20:54914486[N.
_BREAKEND = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")


def mate_locus(features):
    """The far side of a breakend, or None for variants confined to one locus."""
    if str(features.get("svtype", "")) != "BND":
        return None
    # Plan rows carry the notation as variant_alt; `alt` there is the genotype's
    # carrier flag. Dataset features carry it as alt.
    notation = features.get("variant_alt") or features.get("alt", "")
    match = _BREAKEND.search(str(notation))
    if not match:
        # Plans drawn before variant_alt existed have no notation to read; that
        # is a stale plan, not a malformed record.
        logger.debug(f"no mate locus in {notation!r}")
        return None
    return match.group(1), int(match.group(2))


# The four breakend forms. Which side the bracket sits on says whether the mate
# is joined before or after this position; which way it points says whether the
# mate is taken in reverse.
_BREAKEND_FORMS = (  # pattern, mate lands after this position, mate is inverted
    (re.compile(r"^\w*\[([^\[\]:]+):(\d+)\[$"), True, False),
    (re.compile(r"^\w*\]([^\[\]:]+):(\d+)\]$"), True, True),
    (re.compile(r"^\]([^\[\]:]+):(\d+)\]\w*$"), False, False),
    (re.compile(r"^\[([^\[\]:]+):(\d+)\[\w*$"), False, True),
)


def describe_alt(value):
    """The ALT allele as something worth reading, in one column's width.

    Symbolic alleles say what they are already. A breakend does not: nobody
    reads "N]22:43498995]" and sees a join to chromosome 22 at 43.5 Mb without
    working through where the brackets sit and which way they point. The arrow
    is which side of this position the mate lands on, and "inv" is the mate
    arriving reverse-complemented — the pairs crossing that junction point the
    same way instead of towards each other.
    """
    text = str(value or "").strip()
    for pattern, after, inverted in _BREAKEND_FORMS:
        match = pattern.match(text)
        if match:
            contig, position = match.group(1), int(match.group(2))
            return (f"{'→' if after else '←'} {contig}:{position:,}"
                    f"{' inv' if inverted else ''}")
    return text


def for_display(df):
    """Round and flatten a frame so the table reads at a glance."""
    out = df.copy()
    if "variant_alt" in out:
        # Breakend notation is unreadable at a glance; say what it joins to.
        out["variant_alt"] = out["variant_alt"].map(describe_alt)
    if "is_random" in out:
        # Which sampling layer the row came from; must be readable, and must not
        # be flattened by the generic boolean pass below.
        out["is_random"] = out["is_random"].map(
            lambda v: "random" if bool(v) else "quota")
    for column in out.columns:
        if pd.api.types.is_bool_dtype(out[column]):
            out[column] = out[column].map({True: "yes", False: ""})
        elif pd.api.types.is_float_dtype(out[column]):
            # Callers are 0/1 flags; only dhfc carries meaningful decimals.
            out[column] = out[column].map(
                lambda v: "" if pd.isna(v) else
                (f"{v:.0f}" if float(v).is_integer() else f"{v:.3f}")
            )
    return out.fillna("")



# Where the far breakpoint is, decided once per variant and written beside the
# images. It has to be a property of the variant and not of the sample: the
# search only finds the far breakpoint in someone who carries the variant, so
# asking per sample framed the carriers' plots in split view and everyone else's
# as a single window — the layout announced the answer before the annotator had
# looked at anything.
MATE_LOCI_FILE = "mate_loci.json"
_mate_lock = threading.Lock()


def mate_loci_path(vars_report_dir):
    return os.path.join(os.path.dirname(os.path.abspath(vars_report_dir)),
                        MATE_LOCI_FILE)


def load_mate_loci(vars_report_dir):
    """What was decided for this plan, or nothing if it was never worked out."""
    path = mate_loci_path(vars_report_dir)
    try:
        with open(path) as handle:
            return json.load(handle)
    except (FileNotFoundError, ValueError):
        return {}


def save_mate_loci(vars_report_dir, loci):
    path = mate_loci_path(vars_report_dir)
    with _mate_lock:
        temporary = f"{path}.{os.getpid()}.tmp"
        with open(temporary, "w") as handle:
            json.dump(loci, handle, indent=0, sort_keys=True)
        os.replace(temporary, path)


def mate_key(features):
    return f"{features['contig']}:{int(features['start'])}-{int(features['end'])}"


# Beyond this, a cluster of odd mates is more likely a repeat than a breakpoint.
# Genuinely enormous events are recorded with an end and never come through here.
MAX_INFERRED_DISTANCE = 5_000_000


def infer_mate_locus(bam_files, contig, position, window=600, support=5,
                     max_distance=MAX_INFERRED_DISTANCE):
    """The other breakpoint, according to the reads rather than the record.

    Some callers describe an event by one end only: delly writes a 7.5 kb
    deletion as a single base, start 36,705,364 and end 36,705,365, and nothing
    in the record says where it finishes. Drawn from that alone the plot is a
    window of ordinary coverage, because every pair that evidences the deletion
    has its other read far outside it.

    The reads know. Pairs facing the wrong way, or landing improbably far off,
    cluster at the far breakpoint — for that variant, 7.5 kb away, and tightly
    enough to point at it.

    Every sample of the variant is pooled into one search. Asking them one at a
    time would answer from whichever happened to be asked first, and a carrier
    with only a handful of supporting reads could fall under the threshold on
    its own while three of them together clear it. The answer belongs to the
    variant, so the whole cohort of it gets a say.
    """
    import pysam  # noqa: PLC0415

    counts = {}
    for bam_file in bam_files:
        with pysam.AlignmentFile(bam_file) as alignments:
            for read in alignments.fetch(contig, max(position - window, 0),
                                         position + window):
                if (read.is_unmapped or read.is_secondary or read.is_supplementary
                        or read.is_duplicate or not read.is_paired
                        or read.mate_is_unmapped):
                    continue

                same_contig = read.reference_id == read.next_reference_id
                facing_same_way = read.is_reverse == read.mate_is_reverse
                far = same_contig and abs(read.template_length) > 4 * window
                if not (facing_same_way or far or not same_contig):
                    continue

                mate_contig = alignments.get_reference_name(read.next_reference_id)
                # Bucketed to the kilobase: breakpoints are not sharp, and the
                # mates of one junction land within a fragment length of each
                # other.
                bucket = (mate_contig, read.next_reference_start // 1000)
                counts.setdefault(bucket, []).append(read.next_reference_start)

    if not counts:
        return None
    (mate_contig, _), positions = max(counts.items(), key=lambda kv: len(kv[1]))
    if len(positions) < support:
        return None

    middle = sorted(positions)[len(positions) // 2]
    if mate_contig != contig:
        # Only a breakend joins two chromosomes, and a breakend says so in its
        # ALT. A deletion whose odd mates land on another chromosome is reads
        # going astray — a repeat, or a region that maps badly — not the far end
        # of the deletion.
        logger.info(f"far breakpoint of {contig}:{position} looked like "
                    f"{mate_contig}:{middle}, on another chromosome; ignored")
        return None
    distance = abs(middle - position)
    if distance < 2 * window:
        return None  # the same breakpoint over again, not the far one
    if distance > max_distance:
        logger.info(f"far breakpoint of {contig}:{position} looked like "
                    f"{middle}, {distance / 1e6:.1f} Mb away; ignored")
        return None
    return mate_contig, int(middle)


def samplot_intervals(features, max_span=1_000_000, mate=None):
    """The one or two places to draw for this variant.

    Two whenever the far breakpoint is known and too distant to share a window
    with the near one: from the record where it says so, from the breakend
    notation for a BND, and otherwise from `mate` — what was worked out for this
    variant once, from the alignments, and recorded for every sample of it.
    """
    contig = features["contig"]
    start, end = int(features["start"]), int(features["end"])
    _, _, window = samplot_extent(features.get("svtype"), start, end,
                                  features.get("svlen"))

    far = mate_locus(features)
    if not far and end - start > 2 * window:
        far = (contig, end)
    if not far and mate:
        far = (mate[0], int(mate[1]))

    if far:
        return [(contig, start, start + 1), (far[0], far[1], far[1] + 1)]
    return [(contig, start, end)]


# One panel per locus worth looking at, in the order they are shown.
Panel = namedtuple("Panel", "side svtype contig start end label igv")


def panels(features, max_span=1_000_000):
    """The report panels for one row: usually one, two for a breakend.

    The image needs no such list any more — samplot draws both ends of a variant
    in one picture, in split view — but a breakend still gets a second browser
    report, because igv-reports opens on one locus at a time and the far side of
    an inter-chromosomal join is the half worth seeing.
    """
    svtype = str(features.get("svtype", ""))
    contig = features["contig"]
    start = int(features["start"])

    mate = mate_locus(features)
    if mate:
        return [
            Panel("", svtype, contig, start, int(features["end"]),
                  f"{contig}:{start:,}", True),
            Panel("mate", svtype, mate[0], mate[1], mate[1] + 1,
                  f"mate side, {mate[0]}:{mate[1]:,}", True),
        ]
    return [Panel("", svtype, contig, start, int(features["end"]), "", True)]


def expected_outputs(vars_report_dir, variant_id, sample_id, features,
                     max_span=1_000_000):
    """Every file this row needs before it can be served."""
    samplot_path, _ = report_paths(vars_report_dir, variant_id, sample_id)
    paths = [samplot_path]
    for panel in panels(features, max_span):
        _, report_path = report_paths(vars_report_dir, variant_id, sample_id,
                                      side=panel.side)
        paths.append(report_path)
    return paths


# One pool for the whole app. Building it per request made MAX_THREADS meaningless:
# every concurrent request got its own set of workers.
_pool = None
_pool_lock = threading.Lock()
# composite_id -> Future, for work that is running right now. Checking the output
# file alone cannot prevent duplicate work, because the file only appears ~29s
# later, and every request arriving in that window sees "missing" and starts again.
_inflight = {}
_inflight_lock = threading.Lock()


def _get_pool(app):
    global _pool
    with _pool_lock:
        if _pool is None:
            workers = app.config["MAX_THREADS"]
            logger.info(f"starting generation pool with {workers} workers")
            _pool = ThreadPoolExecutor(max_workers=workers, thread_name_prefix="gen")
        return _pool


def generate_variant(variant_id, sample_id, features, vars_report_dir=None, app=None):
    """Produce the samplot image and igv report for one variant x sample."""
    max_span = app.config.get("SAMPLOT_MAX_SPAN", 1_000_000) if app else 1_000_000
    notation = features.get("variant_alt") or features.get("alt")
    bam_file = f"{app.config['BAM_DIR']}/{sample_id}/{sample_id}.bam" if app else None

    mate = load_mate_loci(vars_report_dir).get(mate_key(features))

    samplot_path, _ = report_paths(vars_report_dir, variant_id, sample_id)
    os.makedirs(os.path.dirname(samplot_path), exist_ok=True)
    if not os.path.exists(samplot_path):
        logger.info(f"[samplot] generating {variant_id}__{sample_id}")
        intervals = samplot_intervals(features, max_span, mate)
        run_samplot(app, sample_id, samplot_path, features['svtype'], intervals,
                    svlen=features.get('svlen'))

    for panel in panels(features, max_span):
        _, report_path = report_paths(vars_report_dir, variant_id, sample_id,
                                      side=panel.side)
        os.makedirs(os.path.dirname(report_path), exist_ok=True)
        if os.path.exists(report_path):
            continue
        named = f"{variant_id}__{sample_id}" + (f" ({panel.side})" if panel.side else "")
        logger.info(f"[igv-report] generating {named}")
        # The mate's VCF carries the record's own ALT: the breakend notation is
        # what tells igv.js which join this is.
        alt = notation if panel.side == "mate" else features['alt']
        # panel.end, not the record's: on the mate side of a breakend the two
        # belong to different chromosomes, and igv-reports reads END as an end on
        # the record's own contig. A join from 1:217,134,606 to 5:7,225,546 was
        # written as 5:7,225,546-217,134,607 — past the end of chromosome 5 — and
        # igv.js gave up with "Invalid array length" and an empty second panel.
        #
        # Where the far breakpoint came from the alignments, it is the end of
        # this record even though the caller did not say so, and igv-reports
        # frames on POS..END: without it a 3.9 kb deletion recorded as one base
        # opened 500 bp around the near side, so the picture above showed the
        # event and the browser below showed one edge of it. Same contig only —
        # END is an end on this one — and igv-reports splits the view itself
        # above its --maxlen, so nothing here decides one window or two.
        end = panel.end
        if not panel.side and mate and str(mate[0]) == str(panel.contig):
            end = max(end, int(mate[1]) + 1)
        run_igv_report(app, report_path, panel.contig, panel.start,
                       features['ref'], alt, sample_id,
                       variant_id=variant_id, svtype=features['svtype'],
                       end=end, svlen=features.get('svlen'),
                       side=panel.side or None)


def ensure_variant(variant_id, sample_id, features, vars_report_dir, app):
    """Return a Future for this variant x sample, reusing work already running.

    Both the request handler and the prefetcher come through here, so a given
    variant x sample is only ever generated once.
    """
    composite_id = f"{variant_id}__{sample_id}"
    outputs = expected_outputs(vars_report_dir, variant_id, sample_id, features)

    with _inflight_lock:
        if all(os.path.exists(path) for path in outputs):
            return None  # nothing to wait for

        running = _inflight.get(composite_id)
        if running is not None:
            logger.info(f"{composite_id} already being generated, joining it")
            return running

        def task():
            try:
                generate_variant(variant_id, sample_id, features, vars_report_dir, app)
            finally:
                with _inflight_lock:
                    _inflight.pop(composite_id, None)

        future = _get_pool(app).submit(task)
        _inflight[composite_id] = future
        return future


def prefetch_batch(ev_m, app):
    """Queue every row of a batch for generation. Safe to call more than once."""
    vars_report_dir = app.config['VARS_REPORT_DIR']
    queued = 0
    for _, row in ev_m.iterrows():
        features = app.vds.features_df.loc[row['id']]
        if ensure_variant(row['id'], row['SampleName'], features, vars_report_dir, app):
            queued += 1
    logger.info(f"prefetch: {queued} of {len(ev_m)} rows queued or already running")

def vcf_contigs(app):
    """Contig declarations taken from the dataset's own VCF header.

    These used to be hardcoded GRCh38 names and lengths ("chr1", 248956422)
    while the records carried GRCh37 names ("1"), making every emitted VCF
    internally inconsistent. Reading them from the dataset keeps the two in
    step whichever build it holds.
    """
    header = getattr(app.vds, "header", None)
    # VariantDataset.load rebuilds the header as a Header namedtuple; a raw
    # json-decoded header is a list of blocks instead.
    contigs = getattr(header, "contigs", None)
    if contigs:
        return [(str(name), int(length)) for name, length in contigs]

    for entry in header or []:
        # The contig block is the one holding (name, length) pairs.
        if (isinstance(entry, (list, tuple)) and entry
                and isinstance(entry[0], (list, tuple))
                and len(entry[0]) == 2 and isinstance(entry[0][1], int)):
            return [(str(name), int(length)) for name, length in entry]

    logger.warning("no contig block in the dataset header; emitting VCF without one")
    return []


_SYMBOLIC_ALT = {
    "DEL": "Deletion", "DUP": "Duplication", "INS": "Insertion",
    "INV": "Inversion", "CNV": "Copy number variant", "BND": "Breakend",
}


def write_vcf(chrom, pos, ref, alt, out="variant.vcf", contigs=(),
              variant_id=".", svtype=None, end=None, svlen=None):
    """One structural variant, as a VCF igv-reports can size a view from.

    END matters more than it looks: without it a symbolic ALT is just a point,
    so igv.js opens at POS with the default flanking and the far breakpoint of
    anything larger than the window is simply not on screen. With it, a variant
    longer than --maxlen opens in split view showing both ends.

    Eight columns only. The old header declared a sample column named
    reads_1_fastq — a leftover from someone's test pipeline — and then wrote no
    genotype for it.
    """
    info = []
    if svtype:
        info.append(f"SVTYPE={svtype}")
    if end is not None:
        info.append(f"END={int(end)}")
    if svlen is not None:
        info.append(f"SVLEN={int(svlen)}")

    with open(out, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for name, length in contigs:
            f.write(f"##contig=<ID={name},length={length}>\n")
        for symbol, description in _SYMBOLIC_ALT.items():
            f.write(f'##ALT=<ID={symbol},Description="{description}">\n')
        f.write('##INFO=<ID=SVTYPE,Number=1,Type=String,'
                'Description="Type of structural variant">\n')
        f.write('##INFO=<ID=END,Number=1,Type=Integer,'
                'Description="End position of the variant">\n')
        f.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,'
                'Description="Difference in length between REF and ALT">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write(f"{chrom}\t{pos}\t{variant_id}\t{ref}\t{alt}\t90\tPASS\t"
                f"{';'.join(info) or '.'}\n")


def run_igv_report(app, igv_report_path, chrom, start, ref, alt, variant_sample_name,
                   variant_id=None, svtype=None, end=None, svlen=None, side=None):
    IGVREPORT_BIN = app.config['IGVREPORT_BIN']
    BAM_DIR = app.config['BAM_DIR']
    REFGENE = app.config['REFGENE']
    TWOBIT = app.config.get("TWOBIT", "")
    # Unique per thread: a random 16-bit name collided often enough to matter once
    # several workers ran at the same time.
    tag = f"{os.getpid()}_{threading.get_ident()}"
    # igv.js names the variant track after the file it was read from, so the
    # file is named after the variant and the thread tag moves into a directory
    # of its own — otherwise the track reads "manta_2065_48501_140704708246976".
    scratch = os.path.join(TEMP_DIR, tag)
    os.makedirs(scratch, exist_ok=True)
    vcf_file = os.path.join(scratch, f"{variant_id or 'variant'}.vcf")
    write_vcf(chrom, start, ref, alt, out=vcf_file, contigs=vcf_contigs(app),
              variant_id=variant_id or ".", svtype=svtype, end=end, svlen=svlen)
    bam_file = f"{BAM_DIR}/{variant_sample_name}/{variant_sample_name}.bam"
    output_html = igv_report_path
    tmp_html = f"{output_html}.{tag}.tmp.html"
    logger.info("run_igv_report")

    # The alignment goes through --track-config rather than --tracks, because
    # that is the only way to set colorBy. igv.js draws a read at a time and
    # knows where each one's mate is, so it can mark the odd ones — facing the
    # wrong way, or a mate improbably far off — without the mate being on
    # screen. Left at the default they are all the same grey, and the evidence
    # is there but invisible.
    track_config = f"{scratch}/tracks.json"
    with open(track_config, "w") as handle:
        json.dump([{"url": bam_file, "name": variant_sample_name,
                    "type": "alignment", "format": "bam", "height": 500,
                    "colorBy": "unexpectedPair"}], handle)

    # The only gene track the report gets. igv-reports fails outright on a track
    # path that does not exist, so a missing file is dropped rather than passed
    # as an empty string — the report then has no genes at all.
    tracks = [vcf_file]
    if REFGENE and os.path.exists(REFGENE):
        tracks.append(REFGENE)
    elif REFGENE:
        logger.warning(f"REFGENE not found at {REFGENE}; rendering without genes")

    # Open on the same stretch samplot draws, so the two panels are comparable:
    # --window is the context added around the variant, --flanking how much
    # alignment data is embedded — twice the window, so zooming out shows reads
    # rather than empty space.
    _, _, window = samplot_extent(svtype, start, end if end is not None else start,
                                  svlen)

    title = " ".join(str(part) for part in
                     (variant_id, svtype, side, "in", variant_sample_name) if part)
    # Naming the reference by file keeps igv.org's genome description — and the
    # undrawable RefSeq track it declares — out of the report.
    if TWOBIT:
        reference = ["--twobit", TWOBIT]
        ideogram = app.config.get("IDEOGRAM", "")
        if ideogram:
            reference += ["--ideogram", ideogram]
    else:
        reference = ["--genome", app.config.get("GENOME", "hg19")]

    cmd = [
        IGVREPORT_BIN, vcf_file,
        *reference,
        "--tracks", *tracks,
        "--track-config", track_config,
        "--flanking", str(2 * window),
        "--window", str(window),
        "--info-columns", "SVTYPE", "END", "SVLEN",
        "--title", title,
        "--output", tmp_html
    ]

    # Without this the report loads igv.js from a CDN and shows nothing at all
    # on a machine with no route out.
    template = app.config.get("IGV_TEMPLATE")
    if template and os.path.exists(template):
        cmd += ["--template", template]
    elif template:
        logger.warning(f"IGV_TEMPLATE not found at {template}; "
                       "reports will load igv.js from the CDN")

    logger.info(" ".join(cmd))
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        os.replace(tmp_html, output_html)
        return {"success": True, "stdout": result.stdout, "stderr": result.stderr, "output": output_html}
    except subprocess.CalledProcessError as e:
        logger.error(f"igv-report failed for {variant_sample_name}: {e.stderr}")
        return {"success": False, "stdout": e.stdout, "stderr": e.stderr, "output": output_html}
    finally:
        # These were leaking on every failure.
        for path in (vcf_file, track_config, tmp_html):
            if os.path.exists(path):
                os.remove(path)
        if os.path.isdir(scratch) and not os.listdir(scratch):
            os.rmdir(scratch)

