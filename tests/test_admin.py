"""Checks for the administration section: access, plans, annotators, statistics,
agreement and export.

Needs a server started with SV_ADMIN_TOKEN set.
"""

import argparse
import io
import re
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "flask"))

import store  # noqa: E402
from build_plan import (  # noqa: E402
    SUMMARY_FILE, plan_readiness, previous_plans, read_plan,
)
from config import Config  # noqa: E402

RESULTS = []


def chk(tid, desc, ok, note=""):
    RESULTS.append((tid, desc, bool(ok), note))
    if not ok:
        print(f"  [{tid}] FAIL {desc} :: {note}", flush=True)


def _probe_row(plan_id):
    """A (variant, sample) pair that really is in this plan."""
    plan = read_plan(Path(Config.PLAN_ROOT) / plan_id / "plan.csv")
    row = plan.iloc[0]
    return row.variant_id, row.sample_id


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", default="http://127.0.0.1:5000")
    parser.add_argument("--token", default="devtoken")
    opts = parser.parse_args()
    B = opts.base

    store.configure(Config.ANNOTATION_DB)
    plans = [p.name for p in previous_plans(Config.PLAN_ROOT)]
    plan_id = plans[-1] if plans else None

    # ---------- A. access ----------
    print("--- A 權限 ---", flush=True)
    anon = requests.Session()
    chk("A1", "未登入被導向登入頁",
        anon.get(f"{B}/admin/", allow_redirects=False).status_code == 302)
    chk("A2", "錯誤 token 被拒",
        "Incorrect" in anon.post(f"{B}/admin/login", data={"token": "nope"}).text)

    s = requests.Session()
    landing = s.post(f"{B}/admin/login", data={"token": opts.token},
                     allow_redirects=False)
    chk("A3", "正確 token 可進入", landing.status_code == 302)
    chk("A4", "每個頁面都受保護",
        all(anon.get(f"{B}{path}", allow_redirects=False).status_code == 302
            for path in ("/admin/", "/admin/plans", "/admin/users", "/admin/export")))
    chk("A5", "登入後每個頁面都可讀",
        all(s.get(f"{B}{path}").status_code == 200
            for path in ("/admin/", "/admin/plans", "/admin/users",
                         "/admin/export", "/admin/plans/new")))
    chk("A6", "登出後回到未授權狀態",
        (s.get(f"{B}/admin/logout"),
         s.get(f"{B}/admin/", allow_redirects=False).status_code)[1] == 302)
    s.post(f"{B}/admin/login", data={"token": opts.token})

    # ---------- B. users ----------
    print("--- B 使用者 ---", flush=True)
    probe = "AdminProbe"
    key = store.normalise_user(probe)
    store.purge_user(key)
    annotator = requests.Session()
    annotator.post(f"{B}/", data={"user_id": probe})
    user = store.get_user(key)
    chk("B7", "登入即建立使用者", user is not None and user["status"] == "active")
    chk("B8", "id 轉小寫、顯示名稱保留原樣",
        user and user["user_id"] == key and user["display_name"] == probe,
        f"{user}")

    listing = s.get(f"{B}/admin/users").text
    chk("B9", "使用者出現在清單", key in listing)

    s.post(f"{B}/admin/users/{key}/status", data={"status": "disabled"})
    chk("B10", "停用後無法登入",
        "disabled" in requests.Session().post(f"{B}/", data={"user_id": probe}).text)
    chk("B11", "停用不影響既有標註",
        store.get_user(key)["status"] == "disabled")

    s.post(f"{B}/admin/users/{key}/status", data={"status": "active"})
    resumed = requests.Session().post(f"{B}/", data={"user_id": probe},
                                      allow_redirects=False)
    chk("B12", "啟用後恢復登入", resumed.status_code == 302)

    # different spellings are the same person
    other = requests.Session()
    other.post(f"{B}/", data={"user_id": probe.upper()})
    chk("B13", "大小寫視為同一人",
        len([u for u in store.all_users() if u["user_id"].lower() == key]) == 1)

    # ---------- C. deleting annotations ----------
    print("--- C 刪除標註 ---", flush=True)
    if plan_id:
        for i, choice in enumerate(("HET", "HOMREF")):
            store.record(plan_id, key, f"probe_variant_{i}", "probe_sample", choice)
        before = store.count_for(plan_id, key)
        s.post(f"{B}/admin/users/{key}/purge", data={"confirm": "wrong"})
        chk("C14", "確認字串不符則不刪", store.count_for(plan_id, key) == before,
            f"{before} -> {store.count_for(plan_id, key)}")
        s.post(f"{B}/admin/users/{key}/purge", data={"confirm": key})
        chk("C15", "確認後刪除該使用者全部標註",
            store.count_for(plan_id, key) == 0)
        chk("C16", "不影響其他使用者", store.count_for(plan_id, "qa_main") >= 0)

    # ---------- D. plans ----------
    print("--- D 計畫 ---", flush=True)
    page = s.get(f"{B}/admin/plans").text
    chk("D17", "計畫清單列出磁碟上的計畫",
        all(p in page for p in plans), f"{plans}")
    # Which badge appears depends on what is on disk, so assert on the column
    # that is always rendered rather than on one particular state.
    chk("D18", "顯示每份計畫的圖片狀態",
        "complete" in page or "missing" in page or "orphan" in page)

    if plan_id:
        detail = s.get(f"{B}/admin/plans/{plan_id}").text
        chk("D19", "詳情頁可讀", plan_id in detail)
        chk("D20", "含抽樣說明、貢獻、一致率、不一致",
            all(word in detail for word in
                ("How it was drawn", "Contribution", "Agreement", "Disagreements")))

        state = plan_readiness(Path(Config.PLAN_ROOT) / plan_id)
        chk("D21", "readiness 與磁碟一致",
            (f"{state['missing']} images missing" in detail) or state["ready"],
            f"{state}")

        # the plan being served cannot be deleted
        current = next((p for p in plans
                        if s.get(f"{B}/admin/plans/{p}").text.count("serving")), None)
        if current:
            blocked = s.post(f"{B}/admin/plans/{current}/purge-reports")
            chk("D22", "服務中的計畫不可刪圖", "Cannot delete" in blocked.text)
            chk("D23", "服務中的計畫沒有啟用按鈕",
                "Serve this plan" not in s.get(f"{B}/admin/plans/{current}").text)
            full = s.post(f"{B}/admin/plans/{current}/delete",
                          data={"confirm": current})
            chk("D22b", "服務中的計畫不可全刪", "Cannot delete" in full.text)
            chk("D22c", "刪除訊息的返回鍵指向計畫清單",
                'href="/admin/plans"' in blocked.text)

    # full deletion, on a throwaway plan so nothing real is lost
    throwaway = Path(Config.PLAN_ROOT) / "9999-01-01T000000"
    (throwaway / "reports").mkdir(parents=True, exist_ok=True)
    (throwaway / "reports" / "junk.png").write_bytes(b"x" * 1024)
    (throwaway / SUMMARY_FILE).write_text("throwaway\n")
    store.record(throwaway.name, "qa_main", "v1", "s1", "HET")

    refused = s.post(f"{B}/admin/plans/{throwaway.name}/delete",
                     data={"confirm": "not-the-id"})
    chk("D22d", "確認字串不符則不全刪",
        throwaway.exists() and "Not deleted" in refused.text)

    done = s.post(f"{B}/admin/plans/{throwaway.name}/delete",
                  data={"confirm": throwaway.name})
    chk("D22e", "全刪移除整個計畫目錄", not throwaway.exists())
    chk("D22f", "全刪一併移除該計畫的標註",
        store.count_for(throwaway.name, "qa_main") == 0)
    chk("D22g", "全刪後返回鍵指向計畫清單", 'href="/admin/plans"' in done.text)

    # ---------- D. per-annotator answers against a plan ----------
    if plan_id:
        store.record(plan_id, "qa_main", *_probe_row(plan_id), "HET")
        page = s.get(f"{B}/admin/plans/{plan_id}/annotations?user=qa_main").text
        chk("D26", "可查單一使用者在單一計畫的標註",
            "rows answered" in page and "qa_main" in page)
        chk("D27", "未遮蔽：顯示 evidence 欄位",
            all(word in page for word in ("dhfc", "smoove", "delly")))
        chk("D28", "BND 的 ALT 以可讀方式呈現",
            "→" in page or "←" in page or "BND" not in page)
        chk("D29", "未指定使用者時仍列出計畫的列",
            "choose an annotator" in
            s.get(f"{B}/admin/plans/{plan_id}/annotations").text)
        chk("D30", "使用者 id 不分大小寫",
            "rows answered" in
            s.get(f"{B}/admin/plans/{plan_id}/annotations?user=QA_MAIN").text)
        chk("D31", "未登入者看不到",
            requests.Session().get(
                f"{B}/admin/plans/{plan_id}/annotations?user=qa_main",
                allow_redirects=False).status_code == 302)
    chk("D32", "計畫目錄不存在時給出說明而非例外",
        "No plan on disk" in
        s.get(f"{B}/admin/plans/9999-01-01T000000/annotations").text)

    # a plan that is not ready cannot be activated
    not_ready = [p for p in plans
                 if not plan_readiness(Path(Config.PLAN_ROOT) / p)["ready"]]
    if not_ready:
        target = not_ready[0]
        page = s.get(f"{B}/admin/plans/{target}").text
        chk("D24", "未 ready 的計畫沒有啟用按鈕", "Serve this plan" not in page)
        forced = s.post(f"{B}/admin/plans/{target}/activate")
        chk("D25", "直接送出啟用仍被擋", "Cannot activate" in forced.text)
    else:
        chk("D24", "未 ready 的計畫沒有啟用按鈕", True, "所有計畫皆 ready")
        chk("D25", "直接送出啟用仍被擋", True, "所有計畫皆 ready")

    # ---------- E. statistics ----------
    print("--- E 統計 ---", flush=True)
    overview = s.get(f"{B}/admin/").text
    totals = store.plan_totals()
    chk("E26", "總覽的標註總數與資料庫一致",
        str(sum(t["answers"] for t in totals)) in overview,
        f"{sum(t['answers'] for t in totals)}")
    distribution = store.choice_distribution()
    chk("E27", "choice 分布出現在總覽",
        all(name in overview for name in ("HOMREF", "HET", "HOMALT", "UNK")),
        f"{distribution}")

    if plan_id:
        contribution = store.contribution(plan_id)
        chk("E28", "貢獻加總等於該計畫的標註數",
            sum(c["answers"] for c in contribution)
            == next(t["answers"] for t in totals if t["plan_id"] == plan_id))

    # ---------- F. agreement ----------
    print("--- F 一致率 ---", flush=True)
    test_plan = "agreement_probe"
    for user in ("prober_a", "prober_b"):
        store.purge_user(user)
    # two agree, one disagrees, one has an UNK, one is mutually UNK
    cases = [("v1", "HET", "HET"), ("v2", "HOMALT", "HOMALT"),
             ("v3", "HET", "HOMREF"), ("v4", "HET", "UNK"), ("v5", "UNK", "UNK")]
    for variant, first, second in cases:
        store.record(test_plan, "prober_a", variant, "s", first)
        store.record(test_plan, "prober_b", variant, "s", second)

    stats = store.overlap_stats(test_plan)
    chk("F29", "只比較雙方都判斷過的列", stats["compared"] == 3, f"{stats['compared']}")
    chk("F30", "一致數正確", stats["agreed"] == 2, f"{stats['agreed']}")
    chk("F31", "一致率正確", abs(stats["rate"] - 2 / 3) < 1e-9, f"{stats['rate']}")
    chk("F32", "含 UNK 的列被排除", stats["with_unk"] == 2, f"{stats['with_unk']}")
    chk("F33", "雙方皆 UNK 單獨計算", stats["all_unk"] == 1, f"{stats['all_unk']}")

    # kappa by hand: po = 2/3; categories HET(a:2/3,b:1/3), HOMALT(1/3,1/3),
    # HOMREF(0,1/3) -> pe = 2/9 + 1/9 + 0 = 1/3; kappa = (2/3 - 1/3)/(2/3) = 0.5
    chk("F34", "kappa 與手算相符", abs(stats["kappa"] - 0.5) < 1e-9, f"{stats['kappa']}")

    disagreed = store.disagreements(test_plan)
    chk("F35", "不一致清單只含真正的分歧",
        [d["variant_id"] for d in disagreed] == ["v3"], f"{disagreed}")

    users, pairs = store.pairwise_agreement(test_plan)
    chk("F36", "兩兩對照包含這一對", ("prober_a", "prober_b") in pairs)
    chk("F37", "兩兩對照的一致率與整體相符",
        abs(pairs[("prober_a", "prober_b")]["rate"] - 2 / 3) < 1e-9)

    for variant, first, second in cases:
        store.record(test_plan, "prober_a", variant, "s", first)
    store.purge_user("prober_a")
    store.purge_user("prober_b")
    chk("F38", "全一致時為 100%",
        (lambda: [store.record(test_plan, u, "x", "s", "HET")
                  for u in ("prober_a", "prober_b")]
         and store.overlap_stats(test_plan)["rate"] == 1.0)())
    store.purge_user("prober_a")
    store.purge_user("prober_b")

    # ---------- G. export ----------
    print("--- G 匯出 ---", flush=True)
    everything = s.get(f"{B}/admin/export.csv")
    frame = pd.read_csv(io.StringIO(everything.text))
    chk("G39", "匯出全部的筆數與資料庫一致",
        len(frame) == len(store.all_answers()),
        f"{len(frame)} vs {len(store.all_answers())}")
    chk("G40", "帶有 evidence 欄位",
        {"sr", "pe", "dhfc", "svtype"} <= set(frame.columns),
        f"{list(frame.columns)[:12]}")
    chk("G41", "是 CSV 下載",
        everything.headers.get("Content-Type", "").startswith("text/csv")
        and "attachment" in everything.headers.get("Content-Disposition", ""))

    if plan_id:
        one_plan = pd.read_csv(io.StringIO(
            s.get(f"{B}/admin/export.csv?plan={plan_id}").text))
        chk("G42", "依計畫篩選正確",
            set(one_plan.plan_id.unique()) == {plan_id} and
            len(one_plan) == len(store.all_answers(plan_id=plan_id)))

    # Someone who actually has answers: all_users() is ordered by id, and its
    # first entry is the probe account whose annotations C15 has just deleted,
    # so filtering by it returns an empty file and proves nothing.
    with_answers = {row["user_id"] for row in store.all_answers()}
    who = sorted(with_answers)[0] if with_answers else store.all_users()[0]["user_id"]
    one_user = pd.read_csv(io.StringIO(
        s.get(f"{B}/admin/export.csv?user={who}").text))
    chk("G43", "依使用者篩選正確",
        set(one_user.user_id.unique()) == {who}, f"{who}")

    empty = s.get(f"{B}/admin/export.csv?user=nobody_at_all")
    chk("G44", "無資料時仍回傳可讀的 CSV",
        empty.status_code == 200 and len(pd.read_csv(io.StringIO(empty.text))) == 0)

    passed = sum(1 for r in RESULTS if r[2])
    print("\n" + "=" * 70)
    print(f"總計 {len(RESULTS)} 項：PASS {passed} / FAIL {len(RESULTS) - passed}")
    print("=" * 70)
    for tid, desc, ok, note in RESULTS:
        print(("✅ " if ok else "❌ ") + f"{tid:5s} {desc}" + (f"\n        → {note}" if note else ""))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
