"""Build the numerical rows in the report from the integer certificates."""

from pathlib import Path
from decimal import Decimal
import json

LABELS = {"BAO": "None", "Pantheon": "Pantheon+", "Dovekie": "DES-Dovekie", "Union": "Union3.1"}


def get(name):
    return json.loads(Path("certificates/" + name + ".json").read_text())


def number(v, n=6):
    assert type(v) == int
    return f"{Decimal(v) / 10**6:.{n}f}"


def interval(lo, hi):
    return "[" + number(lo) + ", " + number(hi) + "]"


def row(*cells):
    return "| " + " | ".join(map(str, cells)) + " |"


def rows():
    data = {"kg": [], "cpl": [], "fields": [], "pr3": [], "lite": []}
    sky = get("sky")
    for cat, title in LABELS.items():
        cpl = get(cat + "-CPL")
        lo = cpl["bound"]["lower"]
        hi = cpl["upper"]
        ex = get(cat + "-examples")
        w0, wa = ex["witnesses"]["CPL"]["eq"]
        data["cpl"].append(
            row(
                title,
                interval(lo, hi),
                number(hi - lo),
                f"{w0:.6f}",
                f"{wa:.6f}",
                cpl["bound"]["stats"][0],
            )
        )
        for L in (1, 2):
            r = get(cat + str(L))
            q = r["primal"]
            x = r["bound"]["lower"]
            y = q["upper"]
            data["kg"].append(row(title, L, interval(x, y), number(y - x), number(x - hi)))
            w = r["field"]

            def to9(v):
                return f"{Decimal(v) / 10**9:.9f}"

            data["fields"].append(
                row(
                    title,
                    L,
                    f"{w['x0']:.9f}",
                    to9(q["slope_max_upper"]),
                    to9(q["g_max_upper"]),
                    number(q["bao_upper"]),
                    number(q["cmb_upper"]),
                    number(q["sn_upper"]),
                )
            )
        for name in ["pr3", "lite"]:
            root = name + "-" + cat + "-"

            def total(k):
                x, y = sky["cases"][root + k]["high"]["score"]["total"]
                return f"{Decimal(x + y) / 2000000:.3f}"

            data[name].append(row(title, *[total(k) for k in ["LCDM", "CPL", "switch", "kg1", "kg2"]]))
    return {k: "\n".join(v) for k, v in data.items()}


def verify():
    report = Path("THEOREM_REPORT.md").read_text()
    for key, v in rows().items():
        assert report.count(v) == 1, key
    print("All five result tables match the certificates.", flush=True)


if __name__ == "__main__":
    for k, v in rows().items():
        print(k, v, sep="\n")
