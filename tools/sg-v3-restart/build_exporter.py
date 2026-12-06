"""Link the legacy exporter with a completed Linux/Ninja build of RASPA 95a92a7d.

Run in the same compiler environment and with the same paths as the archived
build. The compiler arguments, C++ module map and link libraries belong to
that build. This script does not reconfigure or write to the old build.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="completed 95a92a7d CMake/Ninja build directory")
    parser.add_argument("output", type=Path, help="path for the legacy exporter executable")
    parser.add_argument("--source", type=Path, default=Path(__file__).with_name("export.cpp"))
    args = parser.parse_args()
    build = args.build.resolve(strict=True)
    source = args.source.resolve(strict=True)
    output = args.output.resolve()
    if not output.parent.is_dir() or output == source or output.is_relative_to(build):
        parser.error("Choose an output in an existing directory outside the historical build.")
    cache = (build / "CMakeCache.txt").read_text()
    home = re.search(r"^CMAKE_HOME_DIRECTORY:INTERNAL=(.*)$", cache, re.MULTILINE)
    if not home:
        parser.error("CMakeCache.txt does not identify the source directory.")
    source_head = subprocess.check_output(
        ["git", "-c", f"safe.directory={home[1]}", "-C", home[1], "rev-parse", "HEAD"], text=True
    ).strip()
    target = "95a92a7d3ff5b662d6db0c133f0004f2bd0703c7"
    if source_head != target:
        parser.error(f"Historical source checkout must be {target} (found {source_head}).")
    commands = subprocess.check_output(
        ["ninja", "-C", str(build), "-t", "commands", "app/raspa3"], text=True
    ).splitlines()
    main_object = "app/CMakeFiles/raspa3.dir/main.cpp.o"
    main_source = str(Path(home[1]) / "app/main.cpp")
    compile_args = next(shlex.split(line) for line in commands if line.endswith(" -c " + main_source))
    link_args = next(shlex.split(line) for line in reversed(commands)
                     if f" {main_object} -o app/raspa3 " in line)
    link_args = link_args[link_args.index("&&") + 1:]
    link_args = link_args[:link_args.index("&&")]
    refs = json.loads((build / "app/CMakeFiles/raspa3.dir/CXXModules.json").read_text())["references"]
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        work = Path(temporary)
        obj = work / "export.o"
        response = work / "modules.rsp"
        imports = sorted(set(re.findall(r"^\s*import\s+([\w.]+)\s*;", source.read_text(), re.MULTILINE)))
        missing = set(imports) - refs.keys()
        if missing:
            parser.error(f"Legacy application has no compiler module paths for {sorted(missing)}.")
        response.write_text("".join(f"-fmodule-file={name}={refs[name]['path']}\n" for name in sorted(refs)))
        for flag, value in [("-MT", obj), ("-MF", work / "export.d"), ("-o", obj), ("-c", source)]:
            compile_args[compile_args.index(flag) + 1] = str(value)
        mod_map = compile_args.index("@" + main_object + ".modmap")
        compile_args[mod_map] = "@" + str(response)
        subprocess.run(compile_args, cwd=build, check=True)
        link_args[link_args.index(main_object)] = str(obj)
        link_args[link_args.index("-o") + 1] = str(work / "export")
        for i, value in enumerate(link_args):
            if value.startswith("--dependency-file="):
                link_args[i] = "--dependency-file=" + str(work / "link.d")
        subprocess.run(link_args, cwd=build, check=True)
        os.replace(work / "export", output)
    print(f"Built {output} using {source_head}", flush=True)


if __name__ == "__main__":
    main()
