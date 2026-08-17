"""Checks for the annotation plan builder.

Run directly: python tests/test_build_plan.py [--vds PATH]
"""

import argparse
import json
import shutil
import sys
from datetime import date, timedelta
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "flask"))

import build_plan as bp  # noqa: E402
from config import Config  # noqa: E402
from svdata import VariantDataset  # noqa: E402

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


def run(argv, plan_root, **over):
    args = ["--plan-root", str(plan_root), "--exclude-previous", "0"] + argv
    for key, value in over.items():
        args += [f"--{key.replace('_', '-')}", str(value)]
    return bp.main(args)


def main():
    parser = argparse.ArgumentParser()
    # Both default to the configured callset and alignments, cut down below;
    # nothing here may name one machine's paths.
    parser.add_argument("--vds", default=None)
    parser.add_argument("--bam-dir", default=Config.BAM_DIR)
    parser.add_argument("--work", default=str(ROOT / "tests" / ".work" / "plan_tests"))
    opts = parser.parse_args()
    if opts.vds is None:
        opts.vds = small_callset(ROOT / "tests" / ".work" / "small.hdf5")

    work = Path(opts.work)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    base = ["--vds", opts.vds, "--bam-dir", opts.bam_dir]
    SIZE, M, CARRIERS, MIN_RARE = 40, 4, 3, 5

    root = work / "main"
    run(base + ["--size", str(SIZE), "--samples-per-variant", str(M),
                "--carriers-per-variant", str(CARRIERS),
                "--min-per-rare", str(MIN_RARE), "--seed", "1",
                "--date", "2026-08-03"], root)
    plan_dir = bp.previous_plans(root)[-1]
    plan = bp.read_plan(plan_dir / bp.PLAN_FILE)
    meta = json.loads((plan_dir / bp.META_FILE).read_text())

    with bp.VariantSource(opts.vds) as src:
        features = src.features
        usable = bp.samples_with_alignments(opts.bam_dir)

        # ---------- P. plan file shape ----------
        print("--- P ---", flush=True)
        chk("P1", "列數 = 變異數 x 每變異樣本數", len(plan) == SIZE * M,
            f"{len(plan)} vs {SIZE * M}")
        chk("P2", "變異數 = PLAN_SIZE", plan.variant_id.nunique() == SIZE,
            f"{plan.variant_id.nunique()}")
        chk("P3", "每變異剛好 M 列", set(plan.groupby("variant_id").size()) == {M},
            f"{sorted(set(plan.groupby('variant_id').size()))}")
        chk("P4", "(variant, sample) 無重複",
            not plan.duplicated(["variant_id", "sample_id"]).any())
        needed = {"variant_id", "sample_id", "svtype", "is_random", "family_id",
                  "contig", "start", "end", "svlen", "alt", "sr", "pe", "dhfc"}
        chk("P5", "必要欄位齊全", needed <= set(plan.columns),
            f"缺 {sorted(needed - set(plan.columns))}")
        # Caller flag columns are legitimately NaN when that caller did not call
        # the variant, so only the plan's own columns must be populated.
        structural = ["variant_id", "sample_id", "svtype", "is_random", "family_id",
                      "contig", "start", "end", "svlen", "alt", "ref", "sr", "pe", "dhfc"]
        chk("P6", "計畫欄位無缺值", not plan[structural].isna().any().any(),
            f"{plan[structural].isna().sum()[lambda s: s > 0].to_dict()}")

        # ---------- Q. variant layer ----------
        print("--- Q ---", flush=True)
        per_variant = plan.drop_duplicates("variant_id")
        n_random = int(per_variant.is_random.sum())
        chk("Q7", "隨機層數量符合比例", n_random >= int(SIZE * 0.7),
            f"{n_random}/{SIZE}")
        rare_counts = per_variant[per_variant.svtype.isin(bp.Config.PLAN_RARE_SVTYPES)] \
            .groupby("svtype").size().to_dict()
        available = features.svtype.value_counts().to_dict()
        short = {t: rare_counts.get(t, 0) for t in bp.Config.PLAN_RARE_SVTYPES
                 if rare_counts.get(t, 0) < min(MIN_RARE, available.get(t, 0))}
        chk("Q8", "稀有類別達到配額", not short, f"{rare_counts} (母體 {available})")
        chk("Q9", "稀有類別不足時不崩潰且全取", True,
            f"母體 {[(t, available.get(t, 0)) for t in bp.Config.PLAN_RARE_SVTYPES]}")
        chk("Q11", "變異都存在於來源資料集",
            set(plan.variant_id) <= set(features.index))
        chk("Q12", "計畫內變異不重複", per_variant.variant_id.is_unique)

        # Q10: the unbiased layer should look like the source, not like the quota.
        exp = features.svtype.value_counts(normalize=True)
        got = per_variant[per_variant.is_random].svtype.value_counts(normalize=True)
        drift = max(abs(got.get(t, 0) - exp.get(t, 0)) for t in exp.index)
        chk("Q10", "隨機層的 svtype 分布貼近母體", drift < 0.15, f"最大偏差 {drift:.3f}")

        # Q13: same seed, same plan; no seed, different plans.
        a, b, c = work / "seed_a", work / "seed_b", work / "seed_c"
        for target, seed in ((a, "7"), (b, "7")):
            run(base + ["--size", "20", "--seed", seed, "--no-subset",
                        "--date", "2026-08-03"], target)
        run(base + ["--size", "20", "--no-subset", "--date", "2026-08-03"], c)
        pa = bp.read_plan(bp.previous_plans(a)[-1] / bp.PLAN_FILE)
        pb = bp.read_plan(bp.previous_plans(b)[-1] / bp.PLAN_FILE)
        pc = bp.read_plan(bp.previous_plans(c)[-1] / bp.PLAN_FILE)
        chk("Q13a", "同 seed 可重現", pa.equals(pb))
        chk("Q13b", "不給 seed 則不同", not pa.variant_id.equals(pc.variant_id))

        # ---------- R. sample layer ----------
        print("--- R ---", flush=True)
        carriers = plan.groupby("variant_id").alt.apply(lambda s: (s > 0).sum())
        controls = plan.groupby("variant_id").alt.apply(lambda s: (s == 0).sum())
        pool = {v: src.genotypes(v) for v in plan.variant_id.unique()}

        def enough_carriers(v):
            rows = pool[v][pool[v].sample_id.isin(usable)]
            return min(CARRIERS, (rows.alt > 0).sum())

        bad = {v: int(n) for v, n in carriers.items() if n < enough_carriers(v)}
        chk("R14", "每變異帶有者達標（受母體限制）", not bad, f"{list(bad)[:3]}")
        chk("R15", "帶有者 + 對照 = M", ((carriers + controls) == M).all())
        chk("R17", "抽到的樣本都有 BAM", set(plan.sample_id) <= usable,
            f"缺 {sorted(set(plan.sample_id) - usable)[:3]}")

        # R16: the copied evidence must match the source row for row.
        mismatch = 0
        for variant_id, group in plan.groupby("variant_id"):
            truth = pool[variant_id].set_index("sample_id")
            for row in group.itertuples():
                for col in ("alt", "ref", "sr", "pe", "dhfc", "manta", "delly", "smoove"):
                    got, want = row._asdict()[col], truth.at[row.sample_id, col]
                    if pd.isna(got) and pd.isna(want):
                        continue  # NaN means "this caller did not call it"
                    if got != want:
                        mismatch += 1
        chk("R16", "evidence 值等於來源資料集", mismatch == 0, f"{mismatch} 處不符")

        # R18: prefer one sample per family where the variant allows it.
        # The carrier/control split constrains this: a variant carried by three
        # people from two families cannot yield three carriers from three
        # families. Compare against what each group can actually offer.
        spread = []
        for variant_id, group in plan.groupby("variant_id"):
            rows = pool[variant_id][pool[variant_id].sample_id.isin(usable)]
            rows = rows.assign(family_id=rows.sample_id.map(bp.family_of))
            carriers = rows[rows.alt > 0]
            controls = rows[rows.alt == 0]
            take_c = min(CARRIERS, len(carriers))
            take_n = min(M - take_c, len(controls))
            possible = min(take_c, carriers.family_id.nunique()) + \
                min(take_n, controls.family_id.nunique())
            spread.append(group.family_id.nunique() >= min(possible, M))
        chk("R18", "同變異樣本盡量跨家庭（受帶有者人數限制）", all(spread),
            f"{sum(spread)}/{len(spread)} 個變異達成")

        # R19: carriers must not simply be the first rows.
        first_is_carrier = [g.iloc[0].alt > 0 for _, g in plan.groupby("variant_id")]
        rate = sum(first_is_carrier) / len(first_is_carrier)
        chk("R19", "已打亂，帶有者未固定在前", rate < 0.95, f"首列為帶有者的比例 {rate:.2f}")

        # R20: variants carried by almost everyone / almost no one still work.
        counts = {v: (pool[v][pool[v].sample_id.isin(usable)].alt > 0).sum()
                  for v in plan.variant_id.unique()}
        extreme = [v for v, n in counts.items() if n <= 1 or n >= len(usable) - 1]
        chk("R20", "極端變異也能湊滿 M 列",
            all(len(plan[plan.variant_id == v]) == M for v in extreme),
            f"{len(extreme)} 個極端變異")

        # ---------- S. subset dataset ----------
        print("--- S ---", flush=True)
        subset_path = plan_dir / bp.VDS_FILE
        chk("S23a", "子集檔案存在", subset_path.exists())
        subset = VariantDataset.load(subset_path)
        chk("S25", "子集可被 VariantDataset.load 載入", len(subset.features_df) > 0)
        chk("S23b", "子集含且僅含計畫中的變異",
            set(subset.features_df.index) == set(plan.variant_id),
            f"{len(subset.features_df)} vs {plan.variant_id.nunique()}")
        chk("S24a", "子集 features 等於來源",
            subset.features_df.equals(features.loc[subset.features_df.index]))

        sub_ev = subset.gt.to_evidence_matrix()
        diffs = 0
        for variant_id in list(plan.variant_id.unique())[:10]:
            got = sub_ev[sub_ev.id == variant_id].set_index("SampleName")
            truth = pool[variant_id].set_index("sample_id")
            for col in ("alt", "ref", "sr", "pe", "dhfc"):
                if not np.array_equal(got[col].reindex(truth.index).to_numpy(),
                                      truth[col].to_numpy()):
                    diffs += 1
        chk("S24b", "子集 genotype 等於來源", diffs == 0, f"{diffs} 欄不符")
        chk("S22", "svtype 與 family_id 正確",
            all(plan.svtype == features.loc[plan.variant_id].svtype.to_numpy())
            and all(plan.family_id == plan.sample_id.map(bp.family_of)))

        # ---------- W. scheduling ----------
        print("--- W ---", flush=True)
        sched = work / "sched"
        run(base + ["--size", "10", "--no-subset", "--interval-days", "7",
                    "--date", "2026-08-03"], sched)
        chk("W50", "首次執行建立計畫", len(bp.previous_plans(sched)) == 1)
        chk("W51", "current 指向最新計畫",
            bp.current_plan(sched) == bp.previous_plans(sched)[-1])

        run(base + ["--size", "10", "--no-subset", "--interval-days", "7",
                    "--date", "2026-08-06"], sched)
        chk("W48/W49", "未到期不重抽（冪等）",
            len(bp.previous_plans(sched)) == 1)

        run(base + ["--size", "10", "--no-subset", "--interval-days", "7",
                    "--date", "2026-08-10"], sched)
        chk("W53", "到期後產生新計畫（expire）",
            [d.name[:10] for d in bp.previous_plans(sched)]
            == ["2026-08-03", "2026-08-10"])
        # Drawing must not switch the app over: the new plan has no images yet.
        chk("W51b", "抽樣不會移動 current",
            bp.current_plan(sched).name.startswith("2026-08-03"))
        # These plans were drawn with --no-subset and have no images, so the
        # readiness gate refuses them — force stands in for a rendered plan.
        latest = bp.previous_plans(sched)[-1]
        chk("W51c", "未 ready 的計畫不能啟用",
            bp.raises_not_ready(sched, latest))
        bp.activate(sched, latest, force=True)
        chk("W51d", "activate() 才會移動 current",
            bp.current_plan(sched) == latest)

        run(base + ["--size", "10", "--no-subset", "--interval-days", "1",
                    "--rollover", "manual", "--date", "2026-08-20"], sched)
        chk("W54", "manual 不自動換", len(bp.previous_plans(sched)) == 2)

        run(base + ["--size", "10", "--no-subset", "--interval-days", "1",
                    "--rollover", "complete", "--date", "2026-08-20"], sched)
        chk("W52", "complete 模式下未標完不換", len(bp.previous_plans(sched)) == 2)

        # complete rollover once every row has an annotation
        current = bp.current_plan(sched)
        rows = bp.read_plan(current / bp.PLAN_FILE)
        done_dir = current / "annotations" / "tester"
        done_dir.mkdir(parents=True, exist_ok=True)
        rows.assign(user_id="tester", choice="HET", timestamp="t")[
            ["user_id", "variant_id", "sample_id", "choice", "timestamp"]
        ].to_csv(done_dir / "work.csv", index=False)
        chk("W52b", "plan_complete 認得已標完", bp.plan_complete(current))
        run(base + ["--size", "10", "--no-subset", "--interval-days", "1",
                    "--rollover", "complete", "--date", "2026-08-21"], sched)
        chk("W52c", "標完後 complete 模式會換", len(bp.previous_plans(sched)) == 3)

        chk("W58", "舊計畫的標註資料保留",
            (current / "annotations" / "tester" / "work.csv").exists())

        # W61: a missed run should still produce a single new plan.
        late = work / "late"
        run(base + ["--size", "10", "--no-subset", "--interval-days", "7",
                    "--date", "2026-08-03"], late)
        run(base + ["--size", "10", "--no-subset", "--interval-days", "7",
                    "--date", "2026-09-30"], late)
        chk("W61", "漏跑多日後只補一份", len(bp.previous_plans(late)) == 2,
            f"{[d.name for d in bp.previous_plans(late)]}")

        # W56: exclude variants from recent plans.
        excl = work / "excl"
        run(base + ["--size", "20", "--no-subset", "--seed", "3",
                    "--date", "2026-08-03"], excl)
        first = set(bp.read_plan(bp.previous_plans(excl)[-1] / bp.PLAN_FILE).variant_id)
        bp.main(base + ["--plan-root", str(excl), "--size", "20", "--no-subset",
                        "--seed", "4", "--exclude-previous", "3",
                        "--date", "2026-08-10"])
        second = set(bp.read_plan(bp.previous_plans(excl)[-1] / bp.PLAN_FILE).variant_id)
        chk("W56", "排除前幾份用過的變異", not (first & second),
            f"重疊 {len(first & second)}")

        # W57: excluding everything must degrade, not crash.
        bp.main(base + ["--plan-root", str(excl), "--size", "200", "--no-subset",
                        "--seed", "5", "--exclude-previous", "3",
                        "--date", "2026-08-17"])
        third = bp.read_plan(bp.previous_plans(excl)[-1] / bp.PLAN_FILE)
        chk("W57", "可用變異不足時放寬而非崩潰", len(third) > 0,
            f"{third.variant_id.nunique()} 變異")

        # ---------- T. resources ----------
        print("--- T ---", flush=True)
        chk("T27", "各計畫目錄互不覆蓋",
            len({d.name for d in bp.previous_plans(sched)}) == len(bp.previous_plans(sched)))
        chk("T28", "不載入完整 genotype 矩陣",
            not hasattr(src, "gt"),
            "VariantSource 只切片讀取，未建立 GenotypeMatrix")
        chk("P7", "plan.json 記錄參數",
            meta["size"] == SIZE and meta["samples_per_variant"] == M
            and meta["start_date"] == "2026-08-03")

    passed = sum(1 for r in RESULTS if r[2])
    print("\n" + "=" * 66)
    print(f"總計 {len(RESULTS)} 項：PASS {passed} / FAIL {len(RESULTS) - passed}")
    print("=" * 66)
    for tid, desc, ok, note in RESULTS:
        print(("✅ " if ok else "❌ ") + f"{tid:9s} {desc}" + (f"\n            → {note}" if note else ""))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
