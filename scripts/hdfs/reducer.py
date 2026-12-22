# reducer.py — сортированный поток "rsid|stage\tdosage" -> статистика
import sys


def main():
    cur_key = None
    carriers = total = dosage_sum = 0
    w = sys.stdout.write
    w("rsid\tstage\tcarriers\ttotal\tallele_count\tallele_freq\tcarrier_frac\n")

    def flush(key, carriers, total, dosage_sum):
        if total == 0:
            return
        rsid, stage = key.split("|")
        w(
            f"{rsid}\t{stage}\t{carriers}\t{total}\t{dosage_sum}\t"
            f"{dosage_sum / (2 * total):.4f}\t{carriers / total:.4f}\n"
        )

    for line in sys.stdin:
        key, _, val = line.strip().partition("\t")
        if key != cur_key:
            if cur_key is not None:
                flush(cur_key, carriers, total, dosage_sum)
            cur_key, carriers, total, dosage_sum = key, 0, 0, 0
        d = int(val)
        total += 1
        dosage_sum += d
        if d >= 1:
            carriers += 1

    if cur_key is not None:
        flush(cur_key, carriers, total, dosage_sum)


if __name__ == "__main__":
    main()
