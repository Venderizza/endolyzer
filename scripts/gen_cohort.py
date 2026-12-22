# gen_cohort.py — синтетическая когорта из variants_reference.csv
# Запуск: python3 gen_cohort.py --target-mb 350

import argparse
import csv
import math
import os
import random

ap = argparse.ArgumentParser()
ap.add_argument("--variants", default="variants_reference.csv")
ap.add_argument("--out", default="data/endometriosis_genotypes.csv")
ap.add_argument("--target-mb", type=float, default=350)
ap.add_argument("--seed", type=int, default=42)
args = ap.parse_args()
random.seed(args.seed)

STAGES, STAGE_P = ["I", "II", "III", "IV"], [0.30, 0.25, 0.25, 0.20]
SEV = {"I": -0.10, "II": 0.0, "III": 0.10, "IV": 0.18}  # сдвиг логита по стадии

V = []
for r in csv.DictReader(open(args.variants, encoding="utf-8")):
    v = dict(r)
    v["eaf"], v["or"] = float(r["eaf"]), float(r["or_per_copy"])
    V.append(v)


def p_case(v, stage, z):
    f, orv = v["eaf"], v["or"]
    p = orv * f / (1 - f + orv * f)  # частота в случаях по байесовской формуле
    logit = math.log(p / (1 - p)) + SEV[stage] + 0.05 * z
    return min(max(1 / (1 + math.exp(-logit)), 0.01), 0.99)


def hwe(p):  # генотип по равновесию Харди–Вайнберга
    u = random.random()
    if u < (1 - p) ** 2:
        return 0
    if u < (1 - p) ** 2 + 2 * p * (1 - p):
        return 1
    return 2


os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
header = [
    "patient_id",
    "age",
    "bmi",
    "stage",
    "pain_vas",
    "gene",
    "rsid",
    "chr",
    "pos",
    "effect_allele",
    "eaf",
    "or_per_copy",
    "dosage",
]
pid = 0
with open(args.out, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(header)
    while fh.tell() < args.target_mb * 1024 * 1024:
        pid += 1
        stage = random.choices(STAGES, STAGE_P)[0]
        age, bmi = random.randint(18, 50), round(random.gauss(24, 4.5), 1)
        pain = min(
            10, max(0, round(random.gauss(7 if stage in ("III", "IV") else 4, 1.8)))
        )
        z = random.gauss(0, 1)
        for v in V:
            d = hwe(p_case(v, stage, z))
            st = (
                stage if random.random() > 0.0005 else random.choice(["V", "unknown"])
            )  # шум
            w.writerow(
                [
                    f"P-{pid:06d}",
                    age,
                    bmi,
                    st,
                    pain,
                    v["gene"],
                    v["rsid"],
                    v["chr"],
                    v["pos"],
                    v["effect_allele"],
                    v["eaf"],
                    v["or"],
                    "NA" if random.random() < 0.01 else d,
                ]
            )  # 1% пропусков

print(
    f"пациенток: {pid}, строк: {pid * len(V)}, "
    f"размер: {os.path.getsize(args.out) / 1024 / 1024:.1f} МБ, вариантов: {len(V)}"
)
