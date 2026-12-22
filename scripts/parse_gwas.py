# parse_gwas.py — GWAS Catalog JSON -> variants_reference.csv
# Запуск: python3 parse_gwas.py   (в каталоге с *.json)

import csv
import glob
import json
import math
import statistics
import sys
from collections import defaultdict

BAD = {"", "?", "NR", "-", "None", "nan"}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def rsid_of(a):
    for s in a.get("snp_allele") or []:
        if s.get("rs_id"):
            return s["rs_id"]
    for s in a.get("snp_effect_allele") or []:
        return s.split("-")[0]
    return None


def allele_of(a):
    for s in a.get("snp_allele") or []:
        al = (s.get("effect_allele") or "").strip()
        if al not in BAD:
            return al
    for s in a.get("snp_effect_allele") or []:
        if "-" in s:
            al = s.split("-", 1)[1].strip()
            if al not in BAD:
                return al
    return None  # '?' -> выбросить


def or_of(a):
    for k in ("or_per_copy_num", "or_value"):
        v = num(a.get(k))
        if v and v > 0:
            return v
    raw = str(a.get("beta") or "")
    b = num(raw)
    if b is not None and "unit" not in raw.lower():
        return math.exp(b)  # beta бинарного признака
    return None  # 'unit increase/decrease' -> выбросить


# --- сбор записей (long-формат, каждая запись хранится отдельно) ---
seen, recs = set(), []
for path in sorted(glob.glob("*.json")):
    for a in (
        json.load(open(path, encoding="utf-8")).get("_embedded", {}).get("associations")
        or []
    ):
        if a.get("association_id") in seen:
            continue  # запись дублируется в двух файлах
        seen.add(a.get("association_id"))
        if a.get("multi_snp_haplotype"):
            continue  # гаплотип — не один SNP
        rs, al, orv = rsid_of(a), allele_of(a), or_of(a)
        if not rs or not al or not orv:
            continue
        chrom, _, pos = ((a.get("locations") or [""])[0]).partition(":")
        recs.append(
            {
                "rsid": rs,
                "allele": al,
                "or": orv,
                "freq": num(a.get("risk_frequency")),
                "p": num(a.get("p_value")) or 1.0,
                "chr": chrom,
                "pos": int(pos) if pos.isdigit() else 0,
                "gene": ",".join(dict.fromkeys(a.get("mapped_genes") or [])),
                "pmid": str(a.get("pubmed_id") or ""),
                "author": (a.get("first_author") or "").split()[0],
            }
        )

# --- приведение всех записей rsID к одной канонической аллели ---
by = defaultdict(list)
for r in recs:
    by[r["rsid"]].append(r)

out, warns = [], []
for rsid, grp in sorted(by.items()):
    # канон = аллель самой значимой записи с известной частотой
    cand = [r for r in grp if r["freq"] is not None] or grp
    canon = min(cand, key=lambda r: r["p"])["allele"]

    aligned = []
    for r in grp:
        if r["allele"] == canon:
            aligned.append({**r, "freq_a": r["freq"], "or_a": r["or"]})
        else:  # другая аллель того же SNP -> флип
            aligned.append(
                {
                    **r,
                    "freq_a": None if r["freq"] is None else 1 - r["freq"],
                    "or_a": 1 / r["or"],
                }
            )

    freqs = [r["freq_a"] for r in aligned if r["freq_a"] is not None]
    ors = [r["or_a"] for r in aligned]
    if len(freqs) > 1 and max(freqs) - min(freqs) > 0.10:
        warns.append(
            f"{rsid}: разброс EAF {min(freqs):.3f}–{max(freqs):.3f} (подгруппы)"
        )
    if not freqs:
        warns.append(f"{rsid}: нет risk_frequency -> исключён из генератора")
        continue

    best = min(aligned, key=lambda r: r["p"])
    out.append(
        {
            "rsid": rsid,
            "chr": best["chr"],
            "pos": best["pos"],
            "gene": best["gene"],
            "effect_allele": canon,
            "eaf": round(statistics.median(freqs), 4),
            "eaf_min": round(min(freqs), 4),
            "eaf_max": round(max(freqs), 4),
            "or_per_copy": round(best["or_a"], 4),
            "or_min": round(min(ors), 4),
            "or_max": round(max(ors), 4),
            "n_records": len(aligned),
            "n_studies": len({r["pmid"] for r in aligned}),
            "p_min": f"{best['p']:.1e}",
            "pmids": ",".join(sorted({r["pmid"] for r in aligned if r["pmid"]})),
            "studies": ",".join(sorted({r["author"] for r in aligned if r["author"]})),
        }
    )

# контроль: каждый rsid из имени файла должен попасть в справочник
expected = {p.split("rs")[-1].split(".json")[0] if False else None for p in []}
for p in sorted(glob.glob("*.json")):
    rs = p.replace(".json", "")
    if rs not in by:
        print(
            f"НЕТ ВАЛИДНЫХ ЗАПИСЕЙ: {rs} (только '?', гаплотипы или количественный beta)",
            file=sys.stderr,
        )

with open("variants_reference.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

print("| rsID | Аллель | Chr:Pos | Ген | EAF | OR | p | n | Источники |")
print("|---|---|---|---|---|---|---|---|---|")
for r in out:
    print(
        f"| {r['rsid']} | {r['effect_allele']} | {r['chr']}:{r['pos']} | {r['gene']} | "
        f"{r['eaf']} | {r['or_per_copy']} | {r['p_min']} | {r['n_studies']} | {r['studies']} |"
    )
print("\n--- предупреждения ---", file=sys.stderr)
for x in warns:
    print(x, file=sys.stderr)
print(f"вариантов в справочнике: {len(out)}", file=sys.stderr)
