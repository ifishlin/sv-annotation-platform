import os
import random
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
import threading

from svdata import get_logger

logger = get_logger()

TEMP_DIR = "temp"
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


def run_samplot(app, sample_id, samplot_path, sv_type, chrom, start, end, flaking_size=1000):
    logger.info("Samplot not found, Generate new one.")
    BAM_DIR = app.config['BAM_DIR']
    SAMPLOT_BIN = app.config['SAMPLOT_BIN']
    bam_file = f"{BAM_DIR}/{sample_id}/{sample_id}.bam"
    # -s/-e are the variant's own coordinates; samplot draws the flanking
    # context itself via -w, so padding them here would misreport the SV extent.
    flanking_size = app.config.get("FLANKING_SIZE", flaking_size)
    cmd = [
        SAMPLOT_BIN, "plot",
        "-n", sample_id,
        "-b", bam_file,
        "-o", tmp_path := f"{samplot_path}.{os.getpid()}.{threading.get_ident()}.tmp.png",
        "-t", sv_type,
        "-c", chrom,
        "-s", str(start),
        "-e", str(end),
        "-w", str(flanking_size // 2)
    ]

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
                    features['contig'], features['start'], features['end'])

    if not os.path.exists(report_path):
        logger.info(f"[igv-report] generating {variant_id}__{sample_id}")
        run_igv_report(app, report_path, features['contig'], features['start'],
                       features['ref'], features['alt'], sample_id)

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
            run_igv_report(app, mate_report, mate_contig, mate_position,
                           features['ref'], "<BND>", sample_id)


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


def write_vcf(chrom, pos, ref, alt, out="variant.vcf", contigs=()):
    with open(out, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for name, length in contigs:
            f.write(f"##contig=<ID={name},length={length}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\treads_1_fastq\n")
        f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t90\tPASS\t.\t.\t.\n")

def run_igv_report(app, igv_report_path, chrom, start, ref, alt, variant_sample_name):
    IGVREPORT_BIN = app.config['IGVREPORT_BIN']
    BAM_DIR = app.config['BAM_DIR']
    REFGENE = app.config['REFGENE']
    # Unique per thread: a random 16-bit name collided often enough to matter once
    # several workers ran at the same time.
    tag = f"{os.getpid()}_{threading.get_ident()}"
    vcf_file = f"{TEMP_DIR}/variant_{tag}.vcf"
    os.makedirs(TEMP_DIR, exist_ok=True)
    write_vcf(chrom, start, ref, alt, out=vcf_file, contigs=vcf_contigs(app))
    bam_file = f"{BAM_DIR}/{variant_sample_name}/{variant_sample_name}.bam"
    output_html = igv_report_path
    tmp_html = f"{output_html}.{tag}.tmp.html"
    logger.info("run_igv_report")

    # The gene track is optional; igv-reports fails outright on a track path that
    # does not exist, so leave it out rather than passing an empty string.
    tracks = [vcf_file, bam_file]
    if REFGENE and os.path.exists(REFGENE):
        tracks.append(REFGENE)
    elif REFGENE:
        logger.warning(f"REFGENE not found at {REFGENE}; rendering without genes")

    cmd = [
        IGVREPORT_BIN, vcf_file,
        "--genome", app.config.get("GENOME", "hg19"),
        "--tracks", *tracks,
        "--title", "Test",
        "--output", tmp_html
    ]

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

