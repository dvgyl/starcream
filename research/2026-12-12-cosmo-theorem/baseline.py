"""Check comparison witnesses with the same likelihood conventions."""

from upper import *


def extract(cat, kind):
    r = json.loads(Path("seeds/" + cat + kind + "fit.json").read_text())
    return {k: r[k] for k in ["params", "x0", "eq", "ends", "offset", "kind"]}


def evaluate_set(cat, records):
    out = {}
    for kind in ["CPL", "switch", "LCDM"]:
        assert records[kind]["kind"] == kind
        out[kind] = witness(cat, records[kind])
    return out


if __name__ == "__main__":
    for cat in cats:
        records = {k: extract(cat, k) for k in ["CPL", "switch", "LCDM"]}
        result = evaluate_set(cat, records)
        print(cat, result, flush=True)
        Path("certificates/" + cat + "-examples.json").write_text(
            json.dumps(dict(catalogue=cat, witnesses=records, primal=result), indent=2) + "\n"
        )
