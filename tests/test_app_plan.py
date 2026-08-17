"""Functional checks for the plan-driven annotation app.

Assumes a server is already running against a plan whose images were generated
by scripts/pregenerate.py.
"""

import argparse
import csv
import glob
import html as _html
import os
import re
import shutil
import sys
import threading
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from build_plan import read_plan  # noqa: E402

sys.path.insert(0, str(ROOT / "flask"))
import store  # noqa: E402
from config import Config  # noqa: E402

RESULTS = []


def chk(tid, desc, ok, note=""):
    RESULTS.append((tid, desc, bool(ok), note))
    if not ok:
        print(f"  [{tid}] FAIL {desc} :: {note}", flush=True)


def _row(page, label):
    m = re.search(rf"<th>{re.escape(label)}</th>\s*<td>(.*?)</td>", page, re.S)
    return _html.unescape(re.sub(r"<[^>]+>", "", m.group(1)).strip()) if m else None


def field(page, label):
    if label == "Variant ID":
        m = re.search(r'card-header[^>]*>\s*<span class="fw-semibold">([^<]+)</span>',
                      page, re.S)
        return m.group(1).strip() if m else None
    if label == "SV Type":
        m = re.search(r'<span class="badge text-bg-secondary">([^<]+)</span>', page)
        return m.group(1).strip() if m else None
    if label in ("AC", "AN"):
        value = _row(page, "AC / AN")
        if not value:
            return None
        parts = [p.strip() for p in value.split("/")]
        return parts[0] if label == "AC" else (parts[1] if len(parts) > 1 else None)
    if label == "Sample Name":
        return _row(page, "Sample")
    return _row(page, label)


def anchor_disabled(page, text):
    """Is the pager's Prev/Next link disabled?

    Anchored on the keyboard hint so it cannot match the navbar's own
    "Next unanswered" button.
    """
    pattern = (rf'<a class="([^"]*)"[^>]*>\s*<span class="kbd">&larr;</span>\s*{text}'
               if text == "Prev" else
               rf'<a class="([^"]*)"[^>]*>\s*{text}\s*<span class="kbd">&rarr;</span>')
    m = re.search(pattern, page, re.S)
    return "disabled" in m.group(1) if m else None


def table_rows(page):
    rows = re.findall(r"<tr>\s*<td[^>]*>\d+</td>(.*?)</tr>", page, re.S)
    return [[_html.unescape(re.sub(r"<[^>]+>", "", c).strip())
             for c in re.findall(r"<td[^>]*>(.*?)</td>", r_, re.S)] for r_ in rows]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", default="http://127.0.0.1:5000")
    # The plan being served, wherever SV_PLAN_ROOT put it — not a fixed path
    # inside the repository.
    parser.add_argument("--plan-dir", default=str(Path(Config.PLAN_ROOT) / "current"))
    opts = parser.parse_args()

    B = opts.base
    plan_dir = Path(opts.plan_dir).resolve()
    plan = read_plan(plan_dir / "plan.csv")
    plan["composite_id"] = plan.variant_id + "__" + plan.sample_id
    reports = plan_dir / "reports"
    work_root = plan_dir / "annotations"

    USER, OTHER = "qa_main", "qa_other"
    # Answers live in the database now, so a clean run has to clear them there
    # as well as on disk.
    store.configure(Config.ANNOTATION_DB)
    plan_id = plan_dir.name
    for user in (USER, OTHER):
        store.forget(plan_id, user)
        shutil.rmtree(work_root / user, ignore_errors=True)
        shutil.rmtree(plan_dir / "archive" / user, ignore_errors=True)

    # ---------- G. pre-generation ----------
    print("--- G 預產 ---", flush=True)
    def outputs_for(r):
        paths = [reports / "samplot" / r.sample_id / f"samplot_{r.composite_id}.png",
                 reports / "igv" / r.sample_id / f"report_{r.composite_id}.html"]
        if r.svtype == "BND":  # a breakend needs its far side rendered too
            paths += [reports / "samplot" / r.sample_id / f"samplot_{r.composite_id}_mate.png",
                      reports / "igv" / r.sample_id / f"report_{r.composite_id}_mate.html"]
        return paths

    missing = [r for r in plan.itertuples()
               if not all(path.exists() for path in outputs_for(r))]
    chk("G1", "計畫的每一列都已預產", not missing, f"{len(missing)} 列缺圖")
    sizes = [(reports / "samplot" / r.sample_id / f"samplot_{r.composite_id}.png").stat().st_size
             for r in plan.itertuples()]
    chk("G2", "圖檔皆非空", min(sizes) > 5000, f"最小 {min(sizes)} bytes")
    chk("G3", "無殘留 .tmp 檔",
        not glob.glob(str(reports / "**" / "*.tmp.*"), recursive=True))

    # ---------- H. batch handout ----------
    print("--- H 取題 ---", flush=True)
    s = requests.Session()
    t0 = time.time()
    s.post(B + "/", data={"user_id": USER})
    first = s.get(f"{B}/validate/0")
    chk("H4", "登入後可取得第一批", first.status_code == 200)
    batch1 = plan.rename(columns={"variant_id": "id", "sample_id": "SampleName"})
    chk("H5", "整份計畫可直接瀏覽（不分批）",
        first.url.endswith("/validate/0"), first.url)
    chk("H6", "位置標示為 1 / 計畫總數",
        re.search(rf'class="now">1</span>\s*<span class="sep">/</span>\s*{len(plan)}',
                  first.text) is not None)
    chk("H7", "最後一列的 Next 停用",
        anchor_disabled(s.get(f"{B}/validate/{len(plan) - 1}").text, "Next") is True)

    sample_pages = list(range(20))
    pages = {i: s.get(f"{B}/validate/{i}").text for i in sample_pages}
    elapsed = time.time() - t0
    chk("H8", "頁面全部命中預產快取（無現場產圖）", elapsed < 15,
        f"取 {len(sample_pages)} 頁共 {elapsed:.1f}s")

    # ---------- I. data shown ----------
    print("--- I 資料呈現 ---", flush=True)
    ok_ids = ok_fields = True
    for i in sample_pages:
        row = batch1.iloc[i]
        page = pages[i]
        if field(page, "Variant ID") != row["id"] or field(page, "Sample Name") != row["SampleName"]:
            ok_ids = False
        want = plan[plan.composite_id == f"{row['id']}__{row['SampleName']}"].iloc[0]
        for label, value in {"Contig": want.contig, "Start": want.start,
                             "End": want.end, "SV Type": want.svtype,
                             "SV Length": want.svlen}.items():
            if field(page, label) != str(value):
                ok_fields = False
                chk("I10", f"{label} 欄位", False,
                    f"num={i}: {field(page, label)!r} != {str(value)!r}")
    chk("I9", "變異/樣本對應批次", ok_ids)
    chk("I10", "features 欄位對應計畫", ok_fields)
    chk("I11", "img/iframe 指向正確組合",
        all(f"/samplot/{batch1.iloc[i]['id']}__{batch1.iloc[i]['SampleName']}" in pages[i]
            for i in sample_pages))
    chk("I12", "BND 顯示斷點警告",
        all("<strong>Breakend</strong>" in pages[i] for i in sample_pages
            if field(pages[i], "SV Type") == "BND"))

    # ---------- BND: both sides of the join ----------
    bnd_rows = [i for i in range(len(plan)) if plan.iloc[i].svtype == "BND"]
    if bnd_rows:
        index = bnd_rows[0]
        row = plan.iloc[index]
        page = s.get(f"{B}/validate/{index}").text
        # plan.csv's `alt` is the carrier flag; the breakend notation is a
        # feature of the variant and only appears on the page — and it is shown
        # in words rather than as N]22:43498995].
        alt = field(page, "ALT")
        mate = re.search(r"[→←]\s*([^\s:]+):([\d,]+)", str(alt))
        cid = f"{row.variant_id}__{row.sample_id}"

        chk("I14", "BND 的 ALT 以可讀方式寫出另一端", mate is not None, str(alt))
        chk("I15", "畫面同時列出兩側座標",
            f"{row.contig}:{row.start}" in page
            and (not mate or f"{mate.group(1)}:{mate.group(2).replace(',', '')}" in page))
        # One image: samplot draws both ends of a breakend in it, side by side,
        # with the pairs that span them joined across the gap. Two reports,
        # because igv-reports opens on one locus at a time.
        chk("I16", "一張 samplot、兩份報告",
            page.count('class="samplot-img"') == 1
            and page.count('class="igv-frame"') == 2,
            f"""samplot {page.count('class="samplot-img"')}, """
            f"""iframe {page.count('class="igv-frame"')}""")
        chk("I17", "mate 側的報告取得到",
            s.get(f"{B}/report/{cid}/mate").status_code == 200)
        chk("I18", "mate 報告與主側報告不同",
            s.get(f"{B}/report/{cid}").content != s.get(f"{B}/report/{cid}/mate").content)

        non_bnd = next(i for i in range(len(plan)) if plan.iloc[i].svtype != "BND")
        other = s.get(f"{B}/validate/{non_bnd}").text
        chk("I19", "非 BND 不會多出第二側",
            other.count('class="samplot-img"') == 1
            and other.count('class="igv-frame"') == 1)
    else:
        for tid in ("I14", "I15", "I16", "I17", "I18", "I19"):
            chk(tid, "BND 兩側檢查", True, "本計畫無 BND")
    chk("I13", "進度顯示整份計畫", f"/ {len(plan)} annotated" in pages[0])

    # ---------- J. annotating ----------
    print("--- J 標註 ---", flush=True)
    ok_submit = ok_next = True
    for i, choice in enumerate(["HOMREF", "HET", "HOMALT", "UNK"]):
        row = batch1.iloc[i]
        r = s.post(B + "/submit", data={"variant_num": i, "variant_id": row["id"],
                   "sample_id": row["SampleName"], "choice": choice},
                   allow_redirects=False)
        if r.status_code != 302:
            ok_submit = False
        if not r.headers.get("Location", "").endswith(f"/validate/{i + 1}"):
            ok_next = False
    chk("J14", "四個選項都能送出", ok_submit)
    chk("J15", "送出後前進下一列", ok_next)

    chk("J16", "標註即時寫入資料庫", store.count_for(plan_id, USER) == 4,
        f"{store.count_for(plan_id, USER)}")
    stored = store.answers_for(plan_id, USER)
    chk("J17", "四種選項都記錄正確",
        {r["choice"] for r in stored.values()} == {"HOMREF", "HET", "HOMALT", "UNK"},
        f'{sorted(r["choice"] for r in stored.values())}')
    chk("J18", "已標註頁顯示提示", "Already annotated as" in s.get(f"{B}/validate/0").text)
    chk("J19", "第一列的 Prev 停用", anchor_disabled(pages[0], "Prev") is True)

    # progress reflects the plan, not just the batch
    page = s.get(f"{B}/validate/0").text
    m = re.search(r'text-body">(\d+)</span> / \d+ annotated', page)
    chk("J20", "本期進度計入已標註數", m and int(m.group(1)) == 4,
        f"顯示 {m.group(1) if m else '?'}")

    # ---------- K. moving through the plan ----------
    print("--- K 瀏覽 ---", flush=True)
    last = s.post(B + "/submit", data={"variant_num": len(plan) - 1,
                  "variant_id": batch1.iloc[-1]["id"],
                  "sample_id": batch1.iloc[-1]["SampleName"], "choice": "HET"},
                  allow_redirects=False)
    chk("K21", "最後一列送出後回到第一個未標的列",
        last.headers.get("Location", "").endswith("/batch"),
        last.headers.get("Location"))

    resume = s.get(B + "/resume", allow_redirects=False)
    chk("K22", "Resume 導向 /batch", resume.headers.get("Location", "").endswith("/batch"))
    landed = s.get(B + "/batch", allow_redirects=False).headers.get("Location", "")
    expected = next(i for i, key in enumerate(plan.composite_id)
                    if key not in store.answers_for(plan_id, USER))
    chk("K23", "Resume 回到第一個未標的列", landed.endswith(f"/validate/{expected}"),
        f"{landed} vs /validate/{expected}")
    chk("K24", "任意位置可直接跳轉",
        s.get(f"{B}/validate/77").status_code == 200
        and field(s.get(f"{B}/validate/77").text, "Variant ID") == batch1.iloc[77]["id"])

    # ---------- L. shared plan across users ----------
    print("--- L 多使用者 ---", flush=True)
    s2 = requests.Session()
    s2.post(B + "/", data={"user_id": OTHER})
    s2.get(f"{B}/validate/0")
    other_first = s2.get(f"{B}/batch", allow_redirects=False).headers.get("Location", "")
    chk("L25a", "新使用者從計畫第一列開始", other_first.endswith("/validate/0"), other_first)
    other_page = s2.get(f"{B}/validate/0").text
    chk("L25b", "兩使用者看到同一列",
        field(other_page, "Variant ID") == batch1.iloc[0]["id"]
        and field(other_page, "Sample Name") == batch1.iloc[0]["SampleName"])

    row = batch1.iloc[0]
    s2.post(B + "/submit", data={"variant_num": 0, "variant_id": row["id"],
            "sample_id": row["SampleName"], "choice": "HOMALT"}, allow_redirects=False)
    mine = {k: v["choice"] for k, v in store.answers_for(plan_id, USER).items()}
    theirs = {k: v["choice"] for k, v in store.answers_for(plan_id, OTHER).items()}
    key = f"{row['id']}__{row['SampleName']}"
    chk("L26", "各自的標註互不污染",
        mine.get(key) == "HOMREF" and theirs.get(key) == "HOMALT",
        f"{mine.get(key)} vs {theirs.get(key)}")
    chk("L27", "兩人可比對同一列（一致率可算）", key in mine and key in theirs)

    # ---------- M. session / robustness ----------
    print("--- M 其他 ---", flush=True)
    cookie = s.cookies.get("session")
    chk("M28", "session cookie 遠低於 4093 bytes", cookie and len(cookie) < 2000,
        f"{len(cookie) if cookie else 0} bytes")

    anon = requests.Session()
    chk("M29", "未登入導回首頁",
        anon.get(f"{B}/validate/0", allow_redirects=False).status_code == 302)
    chk("M30", "越界頁碼不出錯",
        s.get(f"{B}/validate/999").status_code == 200)

    before = store.count_for(plan_id, USER)
    s.get(B + "/resume")
    chk("M31", "Resume 不改動已標資料",
        store.count_for(plan_id, USER) == before, f"{before} -> {store.count_for(plan_id, USER)}")

    work_page = s.get(f"{B}/work/{USER}").text
    shown = len(re.findall(r'<td class="stick-0">\d+</td>', work_page))
    chk("M33", "work 表格顯示整份計畫", shown == len(plan), f"{shown} vs {len(plan)}")
    chk("M35", "表格分成 variant / evidence / answer 三組",
        {"variant", "evidence", "answer"}
        <= set(re.findall(r'class="g-(\w+) text-body-secondary sep-left"', work_page)))

    # finish the plan and check the completion screen
    done = set(store.answers_for(plan_id, USER))
    for r in plan[~plan.composite_id.isin(done)].itertuples():
        store.record(plan_id, USER, r.variant_id, r.sample_id, "HET")
    page = s.get(B + "/batch").text
    chk("M34", "全部標完顯示完成畫面", "has been annotated" in page)

    passed = sum(1 for r in RESULTS if r[2])
    print("\n" + "=" * 70)
    print(f"總計 {len(RESULTS)} 項：PASS {passed} / FAIL {len(RESULTS) - passed}")
    print("=" * 70)
    for tid, desc, ok, note in RESULTS:
        print(("✅ " if ok else "❌ ") + f"{tid:5s} {desc}" + (f"\n        → {note}" if note else ""))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
