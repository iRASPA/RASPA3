"""Fetch or verify published model sources in a new directory outside Git.

This does not install or load the alternate MBX builds. Use --from-cache
with a previous export for offline verification and copying.
"""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from urllib.parse import quote
from urllib.request import urlopen


SOURCES = json.loads(Path(__file__).with_name("additional-sources.json").read_bytes())


def copy_release(release, directory, cache=None):
    repository, pin = release["repository"], release["commit"]
    if repository not in {"paesanilab/MBX", "PhilipZhu/MBX", "paesanilab/Data_Repository"}:
        raise ValueError(repository)
    for entry in release["files"]:
        name = entry["name"]
        target = directory / name
        if directory not in target.resolve().parents or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError(name)
        if cache is not None:
            data = (cache / name).read_bytes()
        else:
            if release["archive"]:
                url = f"https://codeload.github.com/{repository}/tar.gz/{pin}"
            else:
                url = f"https://raw.githubusercontent.com/{repository}/{pin}/{quote(name)}"
            with urlopen(url, timeout=120) as stream:
                data = stream.read(entry["size"] + 1)
        if len(data) != entry["size"] or hashlib.sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError(f"Unexpected bytes for {name}. Verify the upstream revision and archive format.")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--source", choices=list(SOURCES), action="append", help="Repeatable. Default is all.")
    parser.add_argument("--from-cache", type=Path, help="Read a prior export without contacting GitHub")
    args = parser.parse_args()
    dest = args.destination.resolve()
    if dest.exists() or args.destination.is_symlink() or any((p / ".git").exists() for p in dest.parents):
        parser.error("Select a new local directory outside Git")
    dest.parent.mkdir(parents=True, exist_ok=True)
    choices = dict.fromkeys(args.source or SOURCES)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        folder = Path(tmp) / "releases"
        for key in choices:
            cache = args.from_cache / key if args.from_cache else None
            copy_release(SOURCES[key], folder / key, cache)
            print(key, SOURCES[key]["commit"])
        index = {key: SOURCES[key] for key in choices}
        (folder / "additional-sources.json").write_bytes((json.dumps(index, indent=2) + "\n").encode())
        folder.rename(dest)


if __name__ == "__main__":
    main()
