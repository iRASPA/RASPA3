"""Run with python3 -B tests/mbx-tests/check_parameter_catalog.py CLEAN_MBX."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/raspakit/mbx/gpu-pme/generated"))
import catalog
import prepare


def run(*args):
    cmd = [sys.executable, "-B", str(catalog.HERE / "catalog.py"), *map(str, args)]
    return subprocess.check_output(cmd)


def check(root):
    tables, local = catalog.discover(root)
    for path, obj in tables.items():
        assert json.loads(path.read_bytes()) == obj
    mapping = tables[catalog.TABLE]
    terms = mapping["terms"]
    assert len(mapping["monomers"]) == 27 and len(terms) == 76
    assert len(local["fits.json"]) == 63
    assert sum(len(fit.get("coefficients", ())) for fit in local["fits.json"].values()) == 77966
    assert [sum(len(t["models"]) == n for t in terms) for n in range(1, 5)] == [16, 45, 14, 1]
    assert len(local["dispersion.json"]["pairs"]) == 61
    for monomer, record in local["sites.json"].items():
        for name in ("charges", "pol", "polfac"):
            assert len(record[name]) == record["sites"]
        assert record["atoms"] == len(record["c6lr"])
    # Independently enumerate the CUDA generator's actual output.
    def read(name):
        text = (root / "src/potential" / name).read_text(encoding="utf-8")
        assert hashlib.sha256(text.encode()).hexdigest() == prepare.PINS[name]
        return text

    header = prepare.generate(read).split("static constexpr Model models[] = {", 1)[1]
    keys = re.findall(r'\{\{"([^"]+)", "([^"]+)", "([^"]*)"\}', header)
    actual = sorted(sorted(filter(None, key)) for key in keys)
    assert len(actual) == 58 and actual == sorted(t["models"] for t in terms if t["generated_cuda"])
    assert "co2cm590" in json.loads(run("--model", "co2cm590"))["id"]
    for key, entry in tables[catalog.SETTINGS].items():
        for name, settings in entry["settings"].items():
            assert settings == json.loads((root / entry["path"] / "JSON_files" / name).read_bytes())["MBX"]
    assert json.loads(run("--example", "042", "--periodic"))["MBX"]["ttm_pairs"]
    assert not json.loads(run("--example", "042"))["MBX"]["ttm_pairs"]
    with tempfile.TemporaryDirectory() as tmp:
        exported = Path(tmp) / "parameters"
        catalog.export(root, exported, tables, local)
        for row in (exported / "SHA256SUMS").read_text().splitlines():
            digest, name = row.split("  ")
            assert hashlib.sha256((exported / name).read_bytes()).hexdigest() == digest
        for name, blob in local.items():
            assert json.loads((exported / name).read_bytes()) == blob
        try:
            catalog.export(root, exported, tables, local)
        except FileExistsError:
            pass
        else:
            raise AssertionError("Existing export was overwritten")
        changed = exported / "upstream" / terms[0]["file"]
        changed.write_bytes(changed.read_bytes() + b"\n")
        try:
            catalog.discover(exported / "upstream")
        except ValueError as exc:
            assert "clean MBX" in str(exc)
        else:
            raise AssertionError("Modified parameter source was accepted")
    print("76 terms, 58 generated combinations, 60 settings, export digests and negative controls OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for this check")
    check(Path(sys.argv[1]).resolve(strict=True))
