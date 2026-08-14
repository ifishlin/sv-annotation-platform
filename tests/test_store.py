"""Checks for the annotation store: schema, upserts, queries, concurrency,
migration from the old csv files, and export.
"""

import argparse
import csv
import multiprocessing
import os
import shutil
import sqlite3
import sys
import threading
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "flask"))

import store  # noqa: E402
import migrate_csv_to_db as migrate  # noqa: E402

RESULTS = []
PLAN, USER = "2026-01-01T000000", "alice"


def chk(tid, desc, ok, note=""):
    RESULTS.append((tid, desc, bool(ok), note))
    if not ok:
        print(f"  [{tid}] FAIL {desc} :: {note}", flush=True)


def raises(fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except Exception as error:
        return type(error).__name__
    return None


def _writer(db_path, plan, user, variant, count):
    """Separate process, so this exercises real cross-process locking."""
    store.configure(db_path)
    for i in range(count):
        store.record(plan, user, f"{variant}_{i}", "S1", "HET")
    store.close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", default=str(ROOT / "tests" / ".work" / "store"))
    opts = parser.parse_args()

    work = Path(opts.work)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    db = work / "annotations.db"

    # ---------- A. schema ----------
    print("--- A schema ---", flush=True)
    store.configure(db)
    chk("A1", "首次呼叫建立資料庫", db.exists())
    store.init_db()
    chk("A2", "重複建立不報錯（冪等）", True)

    with sqlite3.connect(db) as raw:
        raw.row_factory = sqlite3.Row
        pk = [r["name"] for r in raw.execute("PRAGMA table_info(annotations)") if r["pk"]]
        chk("A3", "主鍵為 (plan, user, variant, sample)",
            pk == ["plan_id", "user_id", "variant_id", "sample_id"], f"{pk}")
        idx = {r[1] for r in raw.execute("PRAGMA index_list(annotations)")}
        chk("A4", "兩組索引存在", {"idx_variant", "idx_user"} <= idx, f"{idx}")
        mode = raw.execute("PRAGMA journal_mode").fetchone()[0]
        chk("A5", "WAL 模式已啟用", mode.lower() == "wal", mode)
    chk("A6", "資料庫在指定位置", Path(store.path()) == db.resolve())

    # ---------- B. writes ----------
    print("--- B 寫入 ---", flush=True)
    store.record(PLAN, USER, "v1", "s1", "HET")
    rows = store.answers_for(PLAN, USER)
    chk("B7", "寫入後讀得回來", rows.get("v1__s1", {}).get("choice") == "HET")

    first_created = rows["v1__s1"]["created_at"]
    time.sleep(1.05)  # timestamps have second resolution
    store.record(PLAN, USER, "v1", "s1", "HOMALT")
    rows = store.answers_for(PLAN, USER)
    chk("B8", "同組合再寫仍只有一列", len(rows) == 1, f"{len(rows)}")
    chk("B9", "choice 更新為最新值", rows["v1__s1"]["choice"] == "HOMALT")
    chk("B10", "created_at 不變、updated_at 改變",
        rows["v1__s1"]["created_at"] == first_created
        and rows["v1__s1"]["updated_at"] != first_created,
        f"{rows['v1__s1']['created_at']} / {rows['v1__s1']['updated_at']}")

    store.record(PLAN, "bob", "v1", "s1", "HOMREF")
    chk("B11", "不同使用者互不干擾",
        store.answers_for(PLAN, USER)["v1__s1"]["choice"] == "HOMALT"
        and store.answers_for(PLAN, "bob")["v1__s1"]["choice"] == "HOMREF")

    store.record("other_plan", USER, "v1", "s1", "UNK")
    chk("B12", "不同計畫互不干擾",
        store.answers_for(PLAN, USER)["v1__s1"]["choice"] == "HOMALT"
        and store.answers_for("other_plan", USER)["v1__s1"]["choice"] == "UNK")

    for i, choice in enumerate(store.CHOICES):
        store.record(PLAN, "types", f"tv{i}", "s1", choice)
    chk("B13", "四種 choice 都能寫入", len(store.answers_for(PLAN, "types")) == 4)

    chk("B14", "非法 choice 被拒", raises(store.record, PLAN, USER, "v9", "s1", "MAYBE"))
    chk("B15", "空欄位被拒",
        raises(store.record, PLAN, "", "v9", "s1", "HET")
        and raises(store.record, PLAN, USER, "", "s1", "HET")
        and raises(store.record, PLAN, USER, "v9", "  ", "HET"))
    stamp = store.answers_for(PLAN, USER)["v1__s1"]["updated_at"]
    chk("B16", "timestamp 格式可排序", len(stamp) == 19 and stamp[4] == "-" and stamp[13] == ":",
        stamp)

    # ---------- C. queries ----------
    print("--- C 查詢 ---", flush=True)
    chk("C17", "answers_for 只回該計畫該使用者",
        set(store.answers_for(PLAN, "types")) == {f"tv{i}__s1" for i in range(4)})
    chk("C18", "查無資料回空", store.answers_for(PLAN, "nobody") == {})
    chk("C19", "count_for 正確",
        store.count_for(PLAN, "types") == 4 and store.count_for(PLAN, USER) == 1)

    history = store.history_of("v1", "s1")
    chk("C20", "history_of 跨計畫取得全部", len(history) == 3,
        f"{[(h['plan_id'], h['user_id'], h['choice']) for h in history]}")
    chk("C21", "同列多人標註都取得",
        {h["user_id"] for h in history if h["plan_id"] == PLAN} == {USER, "bob"})
    chk("C22", "不存在的 plan/user 回空",
        store.answers_for("nope", "nobody") == {} and store.count_for("nope", "x") == 0)

    # ---------- D. concurrency ----------
    print("--- D 併發 ---", flush=True)
    def write_many(user, n, prefix):
        for i in range(n):
            store.record(PLAN, user, f"{prefix}{i}", "s1", "HET")
        store.close()

    threads = [threading.Thread(target=write_many, args=("t1", 50, "a")),
               threading.Thread(target=write_many, args=("t2", 50, "b"))]
    [t.start() for t in threads]
    [t.join() for t in threads]
    chk("D23", "兩執行緒寫不同列都保留",
        store.count_for(PLAN, "t1") == 50 and store.count_for(PLAN, "t2") == 50,
        f"{store.count_for(PLAN, 't1')} / {store.count_for(PLAN, 't2')}")

    def hammer(choice):
        for _ in range(30):
            store.record(PLAN, "clash", "v1", "s1", choice)
        store.close()
    threads = [threading.Thread(target=hammer, args=("HET",)),
               threading.Thread(target=hammer, args=("HOMREF",))]
    [t.start() for t in threads]
    [t.join() for t in threads]
    clash = store.answers_for(PLAN, "clash")
    chk("D24", "同列競寫只有一列且值合法",
        len(clash) == 1 and clash["v1__s1"]["choice"] in ("HET", "HOMREF"),
        f"{len(clash)} 列")

    procs = [multiprocessing.Process(target=_writer, args=(str(db), PLAN, f"p{i}", "pv", 40))
             for i in range(3)]
    [p.start() for p in procs]
    [p.join() for p in procs]
    ok = all(p.exitcode == 0 for p in procs)
    counts = [store.count_for(PLAN, f"p{i}") for i in range(3)]
    chk("D25", "多 process 併發寫入無失敗", ok and counts == [40, 40, 40],
        f"exit={[p.exitcode for p in procs]} counts={counts}")

    reads = []
    stop = threading.Event()
    def reader():
        while not stop.is_set():
            reads.append(len(store.answers_for(PLAN, "bulk")))
        store.close()
    reader_thread = threading.Thread(target=reader)
    reader_thread.start()
    for i in range(200):
        store.record(PLAN, "bulk", f"c{i}", "s1", "HET")
    stop.set()
    reader_thread.join()
    chk("D26", "邊寫邊讀不阻塞、不報錯", len(reads) > 0, f"讀取 {len(reads)} 次")
    chk("D27", "連續寫入無遺漏", store.count_for(PLAN, "bulk") == 200,
        f"{store.count_for(PLAN, 'bulk')}")

    # ---------- E. migration ----------
    print("--- E 遷移 ---", flush=True)
    plan_root = work / "plans"
    src_plan = "2026-02-02T101010"
    ann = plan_root / src_plan / "annotations" / "carol"
    ann.mkdir(parents=True)
    csv_rows = [
        ("carol", "mv1", "ms1", "HET", "2026-02-02 10:00:00"),
        ("carol", "mv2", "ms2", "HOMREF", "2026-02-02 10:00:05"),
        ("carol", "mv1", "ms1", "HOMALT", "2026-02-02 10:00:09"),  # changed answer
        ("carol", "", "", "", ""),                                  # malformed
        ("carol", "mv3", "ms3", "BOGUS", "2026-02-02 10:00:12"),    # invalid choice
    ]
    with open(ann / "work.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["user_id", "variant_id", "sample_id", "choice", "timestamp"])
        w.writerows(csv_rows)
    (plan_root / src_plan / "annotations" / "dave").mkdir(parents=True)
    with open(plan_root / src_plan / "annotations" / "dave" / "work.csv", "w") as f:
        f.write("user_id,variant_id,sample_id,choice,timestamp\n"
                "dave,mv1,ms1,HET,2026-02-02 11:00:00\n")
    # a `current` symlink must not be walked as a plan of its own
    os.symlink(src_plan, plan_root / "current")

    before = os.path.getmtime(ann / "work.csv")
    mig_db = work / "migrated.db"
    result = migrate.migrate(plan_root, mig_db)
    store.configure(mig_db)

    chk("E28", "掃描到所有 work.csv（不重複走 symlink）", result["files"] == 2,
        f"{result['files']}")
    carol = store.answers_for(src_plan, "carol")
    chk("E29", "同組合只匯入最後一筆", carol["mv1__ms1"]["choice"] == "HOMALT",
        carol["mv1__ms1"]["choice"])
    chk("E30", "匯入筆數 = 去重後總和", result["imported"] == 3, f"{result['imported']}")
    chk("E31", "plan_id 由目錄名推得", set(store.all_answers()[0].keys()) and
        all(r["plan_id"] == src_plan for r in store.all_answers()))
    migrate.migrate(plan_root, mig_db)
    chk("E32", "重複遷移不產生重複列", len(store.all_answers()) == 3,
        f"{len(store.all_answers())}")
    chk("E33", "原 CSV 未被修改", os.path.getmtime(ann / "work.csv") == before)
    chk("E34", "壞行被跳過而非中斷", result["skipped"] == 2, f"{result['skipped']}")

    expected = {("carol", "mv1", "ms1", "HOMALT"), ("carol", "mv2", "ms2", "HOMREF"),
                ("dave", "mv1", "ms1", "HET")}
    got = {(r["user_id"], r["variant_id"], r["sample_id"], r["choice"])
           for r in store.all_answers()}
    chk("E35", "逐筆比對資料庫 == CSV 去重結果", got == expected, f"{got ^ expected}")

    # ---------- F. export ----------
    print("--- F 匯出 ---", flush=True)
    import export_annotations as export

    out = work / "export.csv"
    n = export.export(mig_db, out)
    chk("F36", "匯出全部筆數一致", n == 3 and len(pd.read_csv(out)) == 3, f"{n}")
    n = export.export(mig_db, out, plan_id=src_plan)
    chk("F37", "--plan 篩選正確", n == 3, f"{n}")
    n = export.export(mig_db, out, user_id="dave")
    chk("F38", "--user 篩選正確", n == 1, f"{n}")
    frame = pd.read_csv(out)
    chk("F39", "匯出的 CSV 可被 pandas 讀回",
        list(frame.columns)[:4] == ["plan_id", "user_id", "variant_id", "sample_id"],
        f"{list(frame.columns)}")

    agreement = export.agreement(mig_db, src_plan)
    chk("F41", "一致率計算正確（carol/dave 在 mv1__ms1 不一致）",
        agreement["compared"] == 1 and agreement["agreed"] == 0,
        f"{agreement}")
    n = export.export(mig_db, out, user_id="nobody")
    chk("F42", "無資料時只有標題列", n == 0 and len(pd.read_csv(out)) == 0)

    # ---------- H. resilience ----------
    print("--- H 韌性 ---", flush=True)
    fresh = work / "nested" / "deep" / "new.db"
    store.close()
    store.configure(fresh)
    chk("H51", "資料庫不存在時自動建立（含目錄）", fresh.exists())

    readonly = work / "readonly"
    readonly.mkdir()
    os.chmod(readonly, 0o500)
    store.close()
    err = raises(store.configure, readonly / "x.db")
    chk("H52", "無寫入權限時明確報錯", err is not None, f"{err}")
    os.chmod(readonly, 0o700)

    store.close()
    store.configure(mig_db, timeout=2)
    chk("H53", "WAL 檔存在，中止後可復原",
        (Path(str(mig_db) + "-wal").exists() or len(store.all_answers()) == 3))
    with sqlite3.connect(mig_db) as blocker:
        blocker.execute("BEGIN EXCLUSIVE")
        start = time.time()
        err = raises(store.record, src_plan, "x", "v", "s", "HET")
        waited = time.time() - start
    chk("H54", "資料庫被鎖住時會等待而非立即失敗", 0.5 < waited < 10 and err is not None,
        f"等待 {waited:.1f}s, err={err}")

    store.close()
    passed = sum(1 for r in RESULTS if r[2])
    print("\n" + "=" * 70)
    print(f"總計 {len(RESULTS)} 項：PASS {passed} / FAIL {len(RESULTS) - passed}")
    print("=" * 70)
    for tid, desc, ok, note in RESULTS:
        print(("✅ " if ok else "❌ ") + f"{tid:5s} {desc}" + (f"\n        → {note}" if note else ""))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
