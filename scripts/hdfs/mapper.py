# mapper.py — строка CSV -> "rsid|stage\tdosage"
import csv
import os
import signal
import sys

signal.signal(signal.SIGPIPE, signal.SIG_DFL)  # не падать при `| head`


def main():
    i_rsid = int(os.environ.get("COL_RSID", "6"))
    i_stage = int(os.environ.get("COL_STAGE", "3"))
    i_dosage = int(os.environ.get("COL_DOSAGE", "12"))
    bad = 0

    for row in csv.reader(sys.stdin):
        if not row:
            continue
        if row[0].strip() == "patient_id":
            names = [c.strip() for c in row]
            if {"rsid", "stage", "dosage"} <= set(names):
                i_rsid = names.index("rsid")
                i_stage = names.index("stage")
                i_dosage = names.index("dosage")
            continue
        if len(row) <= max(i_rsid, i_stage, i_dosage):
            bad += 1
            continue
        stage, dosage = row[i_stage].strip(), row[i_dosage].strip()
        if stage not in ("I", "II", "III", "IV"):
            continue
        if dosage not in ("0", "1", "2"):
            bad += 1
            continue
        print(f"{row[i_rsid].strip()}|{stage}\t{dosage}")

    if bad:
        print(f"mapper: пропущено строк (NA/некорректные): {bad}", file=sys.stderr)


if __name__ == "__main__":
    main()
