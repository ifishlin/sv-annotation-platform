"""Draw many plans and check each one is valid and the draws are actually random.

Structural invariants are cheap to satisfy by accident; what this adds is the
distributional side — that repeated draws move around, that the unbiased layer
really looks like the source, and that nothing (position, family, sample) is
being favoured run after run.
"""

import argparse
import random
import shutil
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "flask"))

import build_plan as bp  # noqa: E402
from config import Config  # noqa: E402

RESULTS = []

def small_callset(destination, variants=200):
    """A callset small enough to test sampling against, cut from the real one.

    These suites need a pool of a couple of hundred variants: a draw of ten
    plans has to cover most of it for the coverage and uniformity checks to mean
    anything, and against a full callset of 118,000 it never would. They used to
    read a hand-made small_n200.hdf5 sitting beside the cohort on one particular
    machine, which is why they failed the moment they were run anywhere else.
    """
    destination = Path(destination)
    if destination.exists():
        return str(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with bp.VariantSource(Config.FULL_VDS_PATH) as source:
        chosen = list(source.features.index[:variants])
        bp.write_subset(source, chosen, str(destination))
    return str(destination)



def chk(tid, desc, ok, note=""):
    RESULTS.append((tid, desc, bool(ok), note))
    if not ok:
        print(f"  [{tid}] FAIL {desc} :: {note}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    # Both default to the configured callset and alignments, cut down below;
    # nothing here may name one machine's paths.
    parser.add_argument("--vds", default=None)
    parser.add_argument("--bam-dir", default=Config.BAM_DIR)
    parser.add_argument("--runs", type=int, default=10)
    parser.add_argument("--size", type=int, default=30)
    parser.add_argument("--work", default=str(ROOT / "tests" / ".work" / "plan_randomness"))
    # Drawn fresh every run by default — the two real bugs this suite has caught
    # both appeared in about one variant in three hundred, and a fixed seed would
    # have looked at the same three hundred for ever. The seed used is printed so
    # a failure can be replayed exactly: rerun with --seed <n>.
    parser.add_argument("--seed", type=int, default=None)
    opts = parser.parse_args()
    if opts.vds is None:
        opts.vds = small_callset(ROOT / "tests" / ".work" / "small.hdf5")

    seed = opts.seed if opts.seed is not None else random.randrange(2**31)
    random.seed(seed)
    np.random.seed(seed)
    print(f"seed {seed}  (rerun with --seed {seed} to reproduce)\n", flush=True)

    M, CARRIERS, MIN_RARE = 4, 3, 3
    work = Path(opts.work)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    plans = []
    for run in range(opts.runs):
        root = work / f"run{run:02d}"
        bp.main(["--vds", opts.vds, "--bam-dir", opts.bam_dir,
                 "--plan-root", str(root), "--size", str(opts.size),
                 "--samples-per-variant", str(M),
                 "--carriers-per-variant", str(CARRIERS),
                 "--min-per-rare", str(MIN_RARE),
                 "--exclude-previous", "0", "--no-subset",
                 "--seed", str(seed + run),
                 "--date", "2026-08-03"])
        plans.append(bp.read_plan(bp.previous_plans(root)[-1] / bp.PLAN_FILE))
    print(f"produced {len(plans)} plans\n", flush=True)

    with bp.VariantSource(opts.vds) as src:
        features = src.features
        usable = bp.samples_with_alignments(opts.bam_dir)

        # ---------- per-plan invariants ----------
        print("--- 每份計畫的結構 ---", flush=True)
        bad_size, bad_group, bad_carriers, bad_bam, bad_rare, bad_dup = [], [], [], [], [], []
        for i, plan in enumerate(plans):
            if plan.variant_id.nunique() != opts.size or len(plan) != opts.size * M:
                bad_size.append(i)
            if set(plan.groupby("variant_id").size()) != {M}:
                bad_group.append(i)
            if plan.duplicated(["variant_id", "sample_id"]).any():
                bad_dup.append(i)
            if not set(plan.sample_id) <= usable:
                bad_bam.append(i)

            per_variant = plan.drop_duplicates("variant_id")
            for svtype in bp.Config.PLAN_RARE_SVTYPES:
                have = (per_variant.svtype == svtype).sum()
                want = min(MIN_RARE, (features.svtype == svtype).sum())
                if have < want:
                    bad_rare.append((i, svtype, int(have), int(want)))

            for variant_id, group in plan.groupby("variant_id"):
                rows = src.genotypes(variant_id)
                rows = rows[rows.sample_id.isin(usable)]
                want = min(CARRIERS, int((rows.alt > 0).sum()))
                if int((group.alt > 0).sum()) < want:
                    bad_carriers.append((i, variant_id))

        chk("N1", f"{opts.runs} 份計畫的變異數與列數都正確", not bad_size, f"{bad_size}")
        chk("N2", "每變異都是 M 列", not bad_group, f"{bad_group}")
        chk("N3", "無重複配對", not bad_dup, f"{bad_dup}")
        chk("N4", "抽到的樣本都有 BAM", not bad_bam, f"{bad_bam}")
        chk("N5", "稀有類別每份都達標", not bad_rare, f"{bad_rare[:4]}")
        chk("N6", "帶有者數每份都達標", not bad_carriers, f"{bad_carriers[:4]}")

        # ---------- randomness ----------
        print("--- 隨機性 ---", flush=True)
        variant_sets = [set(p.variant_id) for p in plans]
        chk("N7", "各份計畫的變異不完全相同",
            len({frozenset(s) for s in variant_sets}) == len(plans),
            f"{len({frozenset(s) for s in variant_sets})} 種組合 / {len(plans)} 份")

        overlaps = [len(a & b) / opts.size
                    for i, a in enumerate(variant_sets) for b in variant_sets[i + 1:]]
        mean_overlap = float(np.mean(overlaps))
        # Sampling without replacement from a pool of P: expected overlap = size/P.
        expected = opts.size / len(features)
        chk("N8", "兩份計畫的平均重疊接近理論值",
            abs(mean_overlap - expected) < max(0.12, expected * 0.6),
            f"實測 {mean_overlap:.3f} vs 理論 {expected:.3f}")

        # Every variant should be reachable, and none should dominate.
        counts = Counter()
        for s in variant_sets:
            counts.update(s)
        draws = opts.runs * opts.size
        chk("N9", "涵蓋面夠廣（多數變異至少被抽過一次）",
            len(counts) > len(features) * 0.5,
            f"{len(counts)}/{len(features)} 個變異出現過")

        # Uniformity of the random layer: a chi-square over how often each variant
        # is drawn. The quota layer is excluded because it is deliberately biased.
        rnd_counts = Counter()
        n_rnd = 0
        for plan in plans:
            per_variant = plan.drop_duplicates("variant_id")
            picked = per_variant[per_variant.is_random].variant_id
            rnd_counts.update(picked)
            n_rnd += len(picked)
        observed = np.array([rnd_counts.get(v, 0) for v in features.index])
        expected_each = n_rnd / len(features)
        chi2 = float(((observed - expected_each) ** 2 / expected_each).sum())
        pval = float(stats.chi2.sf(chi2, df=len(features) - 1))
        # p > 0.001, not the conventional 0.01: a fair sampler fails a 0.01 test
        # once in a hundred runs by construction, and a suite that cries wolf on
        # a schedule teaches people to ignore it. Real bias in a draw this size
        # drives p orders of magnitude below either threshold.
        chk("N10", "隨機層的變異抽取次數符合均勻分布 (chi-square)", pval > 0.001,
            f"p={pval:.4f}, 每變異平均被抽 {expected_each:.2f} 次")

        # The unbiased layer must mirror the source svtype mix.
        exp_mix = features.svtype.value_counts(normalize=True)
        rnd_rows = pd.concat([p.drop_duplicates("variant_id") for p in plans])
        got_mix = rnd_rows[rnd_rows.is_random].svtype.value_counts(normalize=True)
        drift = max(abs(got_mix.get(t, 0) - exp_mix.get(t, 0)) for t in exp_mix.index)
        chk("N11", "隨機層的 svtype 分布貼近母體", drift < 0.08,
            f"最大偏差 {drift:.3f}")

        # A variant appearing in several plans should not keep drawing the same
        # people, or annotators would see the same rows week after week.
        repeated, identical = 0, 0
        seen = {}
        for plan in plans:
            for variant_id, group in plan.groupby("variant_id"):
                key = frozenset(group.sample_id)
                if variant_id in seen:
                    repeated += 1
                    identical += int(key in seen[variant_id])
                seen.setdefault(variant_id, set()).add(key)
        chk("N12", "同一變異在不同份中抽到的樣本會變動",
            repeated == 0 or identical / repeated < 0.5,
            f"{identical}/{repeated} 次抽到完全相同的樣本組合")

        # No sample should be favoured beyond what the carrier pools force.
        sample_counts = Counter()
        for plan in plans:
            sample_counts.update(plan.sample_id)
        # What this guards against is one sample being picked for everything, or
        # never being picked at all. An exact uniformity bound does not survive
        # both scales: with a dozen samples and one draw per family the spread is
        # structural, not noise.
        total = sum(sample_counts.values())
        top_share = max(sample_counts.values()) / total
        # Most samples should turn up; a few missing is expected when the mean is
        # only a handful of draws each.
        coverage = len(sample_counts) / len(usable)
        chk("N13", "沒有樣本被壟斷，且涵蓋大多數樣本",
            top_share < 0.25 and coverage > 0.9,
            f"最常出現的樣本佔 {top_share:.1%}，涵蓋 {coverage:.0%}"
            f"（{len(sample_counts)}/{len(usable)}）")

        # Blinding: the carrier must not sit in a predictable position.
        position_hits = Counter()
        for plan in plans:
            for _, group in plan.groupby("variant_id"):
                for position, row in enumerate(group.itertuples()):
                    if row.alt > 0:
                        position_hits[position] += 1
        total_hits = sum(position_hits.values())
        spread = max(position_hits.values()) / total_hits if total_hits else 1
        chk("N14", "帶有者在四個位置分布均勻（盲化）", spread < 0.35,
            f"最集中的位置佔 {spread:.1%} {dict(sorted(position_hits.items()))}")

        # Family spread, aggregated over every plan.
        shortfalls = 0
        variants_checked = 0
        for plan in plans:
            for variant_id, group in plan.groupby("variant_id"):
                rows = src.genotypes(variant_id)
                rows = rows[rows.sample_id.isin(usable)]
                rows = rows.assign(family_id=rows.sample_id.map(bp.family_of))
                carriers, controls = rows[rows.alt > 0], rows[rows.alt == 0]
                take_c = min(CARRIERS, len(carriers))
                take_n = min(M - take_c, len(controls))
                # Both bounds matter: each group can only offer as many families
                # as it has, and the two groups may share families, so the union
                # caps the total.
                possible = min(
                    min(take_c, carriers.family_id.nunique())
                    + min(take_n, controls.family_id.nunique()),
                    rows.family_id.nunique(),
                    M,
                )
                variants_checked += 1
                shortfalls += int(group.family_id.nunique() < possible)
        chk("N15", "跨家庭去重全面達成", shortfalls == 0,
            f"{shortfalls}/{variants_checked} 個變異未達成")

    passed = sum(1 for r in RESULTS if r[2])
    print("\n" + "=" * 70)
    print(f"總計 {len(RESULTS)} 項：PASS {passed} / FAIL {len(RESULTS) - passed}")
    print("=" * 70)
    for tid, desc, ok, note in RESULTS:
        print(("✅ " if ok else "❌ ") + f"{tid:5s} {desc}" + (f"\n        → {note}" if note else ""))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
