"""Prepare and promote tested downstream branches for an official RASPA3 release."""

import argparse
import os
from pathlib import Path
import subprocess
import sys


def git(*args):
    result = subprocess.run(["git", *args], text=True, stdout=subprocess.PIPE, check=True)
    return result.stdout.strip()


def ancestor(older, newer):
    status = subprocess.run(["git", "merge-base", "--is-ancestor", older, newer]).returncode
    if status not in (0, 1):
        raise RuntimeError(f"Cannot compare {older} and {newer}")
    return status == 0


def remote_tip(branch):
    ref = "refs/heads/" + branch
    line = git("ls-remote", "--refs", "origin", ref)
    if not line:
        return ""
    git("fetch", "--no-tags", "origin", ref)
    return git("rev-parse", "FETCH_HEAD^{commit}")


DOWNSTREAM_OWNED_FILES = ("README.md", "INSTALLATION.md")


def owned_entries(tree):
    # Include the file mode as well as the blob ID. Missing entries are omitted.
    return {name: git("ls-tree", "--full-tree", tree, "--", name) for name in DOWNSTREAM_OWNED_FILES}


def with_target_readme(tree, target):
    target_entries = owned_entries(target)
    if owned_entries(tree) == target_entries:
        return tree
    # Work on the root tree only; keep every other name and object verbatim.
    owned_bytes = {name.encode("ascii") for name in DOWNSTREAM_OWNED_FILES}
    entries = subprocess.check_output(["git", "ls-tree", "--full-tree", "-z", tree]).split(b"\0")
    entries = [item for item in entries if item and item.split(b"\t", 1)[1] not in owned_bytes]
    for name in DOWNSTREAM_OWNED_FILES:
        entry = target_entries[name]
        if entry:
            entries.append(entry.encode("ascii"))
    return subprocess.check_output(
        ["git", "mktree", "-z"], input=b"".join(item + b"\0" for item in entries)
    ).decode("ascii").strip()


def merge(base, other, message, readme_from):
    if ancestor(other, base):
        # A manually resolved candidate may already contain the release.
        previous = git("rev-parse", base + "^{tree}")
        tree = with_target_readme(previous, readme_from)
        if tree == previous:
            return base
        return git("commit-tree", tree, "-p", base, "-m", "Restore the target repository's root docs")

    result = subprocess.run(
        ["git", "merge-tree", "--write-tree", "--name-only", "--no-messages", "-z", base, other],
        stdout=subprocess.PIPE,
    )
    tree, *conflicts = result.stdout.rstrip(b"\0").split(b"\0")
    owned_conflict = result.returncode == 1 and set(conflicts).issubset(
        {name.encode("ascii") for name in DOWNSTREAM_OWNED_FILES}
    )
    if result.returncode and not owned_conflict:
        details = ", ".join(os.fsdecode(path) for path in conflicts)
        raise RuntimeError(f"git merge-tree failed (exit {result.returncode}): {details}")
    tree = with_target_readme(tree.decode("ascii"), readme_from)
    return git("commit-tree", tree, "-p", base, "-p", other, "-m", message)


def merge_branch(args):
    target = git("rev-parse", "--verify", "--end-of-options", args.target + "^{commit}")
    source = git("rev-parse", "--verify", "--end-of-options", args.source + "^{commit}")
    merged = merge(target, source, f"Merge {args.source} into {args.target}", readme_from=target)
    git("branch", "--", args.new_branch, merged)
    print(f"{args.new_branch} {merged}")


def outputs(**values):
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as stream:
        for key, value in values.items():
            print(f"{key}={value}", file=stream)
            print(f"{key}={value}")


def prepare(args):
    base = remote_tip("main")
    if not base:
        raise RuntimeError("Downstream main does not exist")
    # The backup includes v3.0.30. Older publications predate this workflow.
    releases = sorted(line.split("\t") for line in args.releases.read_text(encoding="utf-8").splitlines())
    for date, tag in releases:
        if date < "2026-05-31T07:44:20Z":
            continue
        ref = "refs/tags/" + tag
        git("check-ref-format", ref)
        git("fetch", "--no-tags", args.upstream, ref)
        release = git("rev-parse", "FETCH_HEAD^{commit}")
        if ancestor(release, base):
            continue

        branch = "sync-to-upstream/" + tag
        candidate = remote_tip(branch)
        if not candidate:
            # Publish the starting point first so conflicts have a branch for repair.
            if not args.dry_run:
                git("push", "--force-with-lease=refs/heads/" + branch + ":",
                    "origin", base + ":refs/heads/" + branch)
            candidate = base
        try:
            tested = merge(candidate, base, f"Merge current downstream main into {branch}", readme_from=base)
            tested = merge(tested, release, f"Merge official RASPA3 {tag} into downstream", readme_from=base)
        except (RuntimeError, subprocess.CalledProcessError) as error:
            raise RuntimeError(f"Resolve the merge on {branch} and rerun.\n{error}") from error

        if tested != candidate and not args.dry_run:
            git("push", "--force-with-lease=refs/heads/" + branch + ":" + candidate,
                "origin", tested + ":refs/heads/" + branch)
        outputs(sha=tested, base=base, branch=branch, release=release, tag=tag)
        return
    print("All published upstream releases are present in downstream main.")
    outputs(sha="")


def promote(args):
    if remote_tip(args.branch) != args.sha or remote_tip("main") != args.base:
        raise RuntimeError("Downstream main or the sync branch changed. Rerun for a fresh validation.")
    if not ancestor(args.base, args.sha) or not ancestor(args.release, args.sha):
        raise RuntimeError("Validated commit must contain the downstream base and the upstream release")
    if owned_entries(args.sha) != owned_entries(args.base):
        raise RuntimeError("The sync candidate changes downstream-owned README.md or INSTALLATION.md")
    # If identified as a release alias, mbx must be advanced with main, never overwritten.
    alias = remote_tip("mbx")
    leases = ["--force-with-lease=refs/heads/main:" + args.base]
    refs = [args.sha + ":refs/heads/main"]
    if alias:
        if not ancestor(alias, args.sha):
            raise RuntimeError("Downstream mbx diverged. Reconcile the two combined branches first.")
        leases.append("--force-with-lease=refs/heads/mbx:" + alias)
        refs.append(args.sha + ":refs/heads/mbx")
    git("push", "--atomic", *leases, "origin", *refs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    stage = sub.add_parser("prepare")
    stage.add_argument("releases", type=Path)
    stage.add_argument("--dry-run", action="store_true")
    stage.add_argument("--upstream", default="https://github.com/iRASPA/RASPA3.git")
    finish = sub.add_parser("promote")
    for name in ("base", "branch", "sha", "release"):
        finish.add_argument(name)
    local = sub.add_parser("merge-branch", help="Create a local merge branch that keeps the target root README")
    local.add_argument("target")
    local.add_argument("source")
    local.add_argument("new_branch")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args)
    elif args.action == "promote":
        promote(args)
    else:
        merge_branch(args)


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
