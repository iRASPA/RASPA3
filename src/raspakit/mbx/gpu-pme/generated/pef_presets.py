"""Index and optionally copy the 30 MB-nrg input examples in MBX 1.4.0.

These are MBX example inputs. Their boxes, cutoffs, interaction exclusions and
TTM choices are case-specific. Do not apply them globally to RASPA simulations.
"""

from hashlib import sha256
import json
from pathlib import Path
import re


# MBX 0e01b75b47611d7d51f27a34b112bdc5e2090a50. The fingerprint covers
# sorted SHA256SUMS for the license and 360 inputs, normalized to LF only
# when matching a checkout. Exported bytes and individual digests are exact.
_FINGERPRINT = "8b92118a1c0dc2874af8f3f15681890a5eea82f1729f443a861f10d2119d4dfe"
_CONFIGS = ("mbx.json", "mbx_pbc.json")
_INPUTS = ("C++/input.nrg", "fortran/input", "fortran/input.xyz", "python/input.xyz") + tuple(
    f"{language}/{filename}"
    for language in ("C++", "fortran", "python", "JSON_files")
    for filename in _CONFIGS
)


def _path(root, name):
    path = root
    for part in Path(name).parts:
        path = path / part
        if path.is_symlink() or getattr(path, "is_junction", lambda: False)():
            raise ValueError(f"Refusing linked example path {path}")
    return path


def presets(root, dest=None):
    """Return the MB-nrg presets in ID order and export only verified inputs.

    Paths are relative to the upstream checkout and to the export directory.
    ID 001 is a separate MB-pol example. The declared model IDs here come
    from input.nrg, preserving repetitions in the monomers field.
    """
    root = Path(root).resolve(strict=True)
    folders = _path(root, "examples/PEFs")
    cases = sorted(p.name for p in folders.iterdir()
                   if re.fullmatch(r"[0-9]{3}_[a-z0-9-]+_mb-nrg_[a-z0-9]+", p.name))
    if len(cases) != 30:
        raise ValueError(f"Expected 30 MB-nrg examples in {folders}, found {len(cases)}")

    files = {"LICENSE": _path(root, "LICENSE").read_bytes()}
    for case in cases:
        for relative in _INPUTS:
            name = f"examples/PEFs/{case}/{relative}"
            files[name] = _path(root, name).read_bytes()
    fingerprint = sha256()
    for name, raw in sorted(files.items()):
        digest = sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
        fingerprint.update(f"{digest}  {name}\n".encode())
    if fingerprint.hexdigest() != _FINGERPRINT:
        raise ValueError("MBX license or example inputs differ from pinned MBX 0e01b75")

    entries = []
    for case in cases:
        path = f"examples/PEFs/{case}"
        monomers = re.findall(r"^MONOMER\s+(\S+)", files[f"{path}/C++/input.nrg"].decode(), re.M)
        entries.append({
            "id": case[:3],
            "path": path,
            "models": list(dict.fromkeys(monomers)),
            "monomers": monomers,
            "settings": {k: json.loads(files[f"{path}/JSON_files/{k}"])["MBX"] for k in _CONFIGS},
            "sha256": {f"{path}/{k}": sha256(files[f"{path}/{k}"]).hexdigest() for k in _INPUTS},
        })

    if dest is not None:
        dest = Path(dest)
        if dest.is_symlink() or getattr(dest, "is_junction", lambda: False)():
            raise ValueError(f"Refusing linked destination {dest}")
        dest = dest.resolve()
        if dest == root or root in dest.parents:
            raise ValueError("Export the examples outside the MBX source tree")
        pending = []
        for name, raw in files.items():
            target = _path(dest, name)
            if target.exists():
                if not target.is_file() or target.read_bytes() != raw:
                    raise FileExistsError(f"Refusing to overwrite {target}")
            else:
                pending.append((target, raw))
        for target, raw in pending:
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as out:
                out.write(raw)
    return entries
