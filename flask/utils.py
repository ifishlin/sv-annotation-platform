import os
import random
import re
import subprocess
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


def run_samplot(app, sample_id, samplot_path, sv_type, chrom, start, end,
                svlen=None):
    BAM_DIR = app.config['BAM_DIR']
    SAMPLOT_BIN = app.config['SAMPLOT_BIN']
    bam_file = f"{BAM_DIR}/{sample_id}/{sample_id}.bam"
    # -s/-e are the variant's own coordinates; samplot draws the flanking
    # context itself via -w, so padding them here would misreport the SV extent.
    start, end, window = samplot_extent(sv_type, start, end, svlen)

    cmd = [
        SAMPLOT_BIN, "plot",
        "-n", sample_id,
        "-b", bam_file,
        "-o", tmp_path := f"{samplot_path}.{os.getpid()}.{threading.get_ident()}.tmp.png",
        "-t", sv_type,
        "-c", str(chrom),
        "-s", str(start),
        "-e", str(end),
        "-w", str(window),
        # How far an insert size must sit from the mean before samplot draws the
        # pair. The default of 4 stdevs shows almost nothing for insertions,
        # whose signal is a handful of shortened pairs and split reads.
        "-z", str(app.config.get("SAMPLOT_Z", 2)),
    ]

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


def expected_outputs(vars_report_dir, variant_id, sample_id, features):
    """Every file this row needs before it can be served."""
    paths = list(report_paths(vars_report_dir, variant_id, sample_id))
    if mate_locus(features):
        paths += list(report_paths(vars_report_dir, variant_id, sample_id, side="mate"))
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
    samplot_path, report_path = report_paths(vars_report_dir, variant_id, sample_id)
    os.makedirs(os.path.dirname(samplot_path), exist_ok=True)
    os.makedirs(os.path.dirname(report_path), exist_ok=True)

    if not os.path.exists(samplot_path):
        logger.info(f"[samplot] generating {variant_id}__{sample_id}")
        run_samplot(app, sample_id, samplot_path, features['svtype'],
                    features['contig'], features['start'], features['end'],
                    svlen=features.get('svlen'))

    if not os.path.exists(report_path):
        logger.info(f"[igv-report] generating {variant_id}__{sample_id}")
        run_igv_report(app, report_path, features['contig'], features['start'],
                       features['ref'], features['alt'], sample_id,
                       variant_id=variant_id, svtype=features['svtype'],
                       end=features['end'], svlen=features.get('svlen'))

    # A breakend joins two loci. Rendering only the side the record is filed
    # under shows the annotator half the evidence, and for an inter-chromosomal
    # join the half that is missing is the informative one.
    mate = mate_locus(features)
    if mate:
        mate_contig, mate_position = mate
        mate_samplot, mate_report = report_paths(vars_report_dir, variant_id,
                                                 sample_id, side="mate")
        if not os.path.exists(mate_samplot):
            logger.info(f"[samplot] generating mate side of {variant_id}__{sample_id}")
            run_samplot(app, sample_id, mate_samplot, "BND",
                        mate_contig, mate_position, mate_position + 1)
        if not os.path.exists(mate_report):
            logger.info(f"[igv-report] generating mate side of {variant_id}__{sample_id}")
            # The record's own ALT names the join, so it is what belongs in the
            # mate's VCF too — "<BND>" said only that this was a breakend, not
            # which one, and igv.js had nothing to draw the connection from.
            notation = features.get("variant_alt") or features.get("alt")
            run_igv_report(app, mate_report, mate_contig, mate_position,
                           features['ref'], notation, sample_id,
                           variant_id=variant_id, svtype="BND", side="mate side")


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

    # The only gene track the report gets. igv-reports fails outright on a track
    # path that does not exist, so a missing file is dropped rather than passed
    # as an empty string — the report then has no genes at all.
    tracks = [vcf_file, bam_file]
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
        for path in (vcf_file, tmp_html):
            if os.path.exists(path):
                os.remove(path)
        if os.path.isdir(scratch) and not os.listdir(scratch):
            os.rmdir(scratch)

