#!/usr/bin/env python3
"""The headers that an installation of the prepared MBX gets are complete.

`make install` of MBX copies the headers that src/Makefile.am lists (nobase_include_HEADERS). A header of RASPA
that the preparation adds to the tree and includes from a listed header, without listing it, is found in the build
of this tree and missing from an installation: RASPA then fails to compile against MBX_ROOT. This reads the
prepared tree, from the headers that RASPA includes: every file that they include with quotes, directly or
through another header, and that is in the tree, has to be listed.

Usage: verify_mbx_headers.py <prepared MBX source directory> <header that RASPA includes>...
"""
import pathlib
import re
import sys


def listed_headers(makefile):
    text = makefile.read_text(encoding="utf-8").replace("\\\n", " ")
    headers = set()
    for line in text.splitlines():
        match = re.match(r"\s*\w+_headers\s*\+?=(.*)", line)
        if match:
            headers.update(match.group(1).split())
    return headers


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    source = (pathlib.Path(sys.argv[1]) / "src").resolve()
    listed = listed_headers(source / "Makefile.am")
    if not listed:
        sys.exit(f"no headers are listed in {source / 'Makefile.am'}")
    missing = []
    pending = list(sys.argv[2:])
    seen = set()
    while pending:
        name = pending.pop()
        if name in seen:
            continue
        seen.add(name)
        path = source / name
        if not path.is_file():
            # (a header of an optional part that this preparation does not have)
            continue
        if name not in listed:
            missing.append(f"{name} is included and Makefile.am does not install it")
        text = path.read_text(encoding="utf-8", errors="replace")
        for included in re.findall(r'^[ \t]*#[ \t]*include[ \t]*"([^"]+)"', text, re.MULTILINE):
            # (as the compiler looks: next to the including file, then from the include directory)
            for candidate in (path.parent / included, source / included):
                if candidate.is_file():
                    pending.append(candidate.resolve().relative_to(source).as_posix())
                    break
    if missing:
        sys.exit("The installed headers of the prepared MBX are not complete:\n  " + "\n  ".join(sorted(missing)))
    print(f"{len(seen)} headers that RASPA includes from MBX are all installed")


if __name__ == "__main__":
    main()
