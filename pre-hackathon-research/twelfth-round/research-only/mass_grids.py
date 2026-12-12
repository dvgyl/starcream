"""Extract only the pulsar mass tables from the four specified public archives."""
from hashlib import md5, sha256
import io
import json
from pathlib import Path
import pickletools
import struct
import sys
import zipfile

FILES = {
    "ModelAveraged": ("model", "2be09b2b0cbaf7191821d18484b22414",
                      "6dc5570b0da094fb2e193335882f9812b598e67a6479ce5d3a68352f9624608e"),
    "DMX3.0": ("DMX3.0", "3ab27c8e384420f09545eb5cb499487c",
               "baaa8b6e37dd43023b155961fdedff32483a9971eaae886e58d407a7f6411fb9"),
    "DMX6.5": ("DMX6.5", "5e0d47c65a7818a0bbde35c527c3b47f",
               "54aaaee04b5215f7171bf7b6d357b0549961dc9d09c6cf9bf700c25e278639e3"),
    "DMXhybrid": ("DMXhybrid", "3dd44bfc4563849092f5489501960dbd",
                  "f152d5c58d63aa3fa02def906c25829ca15a65a71127da142367347c9a5dee00"),
}


def extract(folder, tag):
    alias, archive_md5, digest = FILES[tag]
    filename = f"gridPDFs.J0740+6620.{tag}.npz"
    path = folder / filename
    if not path.exists():
        path = folder / (alias + ".npz")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest or md5(raw).hexdigest() != archive_md5:
        raise ValueError("The archive differs from the public release.")
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        data = archive.read("grid_PDF_data.npy")
    assert data.startswith(b"\x93NUMPY\x01\x00")
    offset = 10 + int.from_bytes(data[8:10], "little")
    assert offset == 128 and data[127] == 10 and b"'descr': '|O'" in data[:offset]
    # Read data literals only. Do not execute instructions in the archive.
    ops = [(op.name, value) for op, value, pos in pickletools.genops(data[offset:])]
    assert ops[-1][0] == "STOP"

    def key(label):
        ix, = [i for i, (name, arg) in enumerate(ops)
               if name == "BINUNICODE" and arg == label]
        return ix

    def column(label, after):
        seq = ops[key(label) + 1:key(after)]
        assert ("BININT2", 500) in seq
        body, = [arg for name, arg in seq if name == "BINBYTES"]
        return struct.unpack("<500d", body)

    if tag == "ModelAveraged":
        grid = column("M1", "pdf2D_M2M1")
        weights = column("pdf_M1", "pdf_M2")
    else:
        grid = column("M1", "pdf_M2")
        weights = column("pdf_M1", "M1")
    block = ops[key("credible_interval_M1"):key("credible_interval_M2")]
    ci = [struct.unpack("<d", v)[0] for name, v in block if name == "SHORT_BINBYTES"]
    assert len(ci) == 5 and sorted(ci) == ci
    assert all(x in grid for x in ci)
    return grid, dict(file=filename, bytes=len(raw), md5=archive_md5, sha256=digest,
                      pdf_M1=weights, credible_interval_M1=ci)


def main(folder):
    models = {}
    grid = None
    for tag in FILES:
        x, models[tag] = extract(folder, tag)
        if grid is None:
            grid = x
        assert x == grid
    doc = {
        "source": "E. Fonseca et al. (2021). Refined Mass and Geometric Measurements "
                  "of the High-Mass PSR J0740+6620: Probability Density Functions and "
                  "their Credible Intervals. Zenodo, version 1.",
        "doi": "https://doi.org/10.5281/zenodo.4773599",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "changes": "Extracted the three M1 fields from the four final timing grids. "
                   "Stored the shared mass grid once. The decimal values recover the "
                   "original binary64 numbers. The weights retain their original scale.",
        "extractor_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "M1": grid,
        "models": models,
    }
    print(json.dumps(doc, indent=1, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
