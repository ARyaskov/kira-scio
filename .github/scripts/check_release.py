"""Resolve a stable tag on main and check availability in the sparse index."""

import json
import os
from pathlib import Path
import re
import subprocess
import tomllib

CRATE = "kira-scio"
INDEX = "https://index.crates.io/ki/ra/kira-scio"
NUMBER = r"(?:0|[1-9][0-9]*)"
STABLE = re.compile(rf"v?({NUMBER}\.{NUMBER}\.{NUMBER})")


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def resolve(tag, expected=None, *, publishing=False):
    match = STABLE.fullmatch(tag)
    if not match:
        raise ValueError("Expected a stable tag such as v1.2.3 or 1.2.3")
    revision = git("rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}")
    if expected and revision != git("rev-parse", "--verify", f"{expected}^{{commit}}"):
        raise ValueError("Tag differs from the expected commit")
    if publishing and (not expected or git("rev-parse", "HEAD") != revision):
        raise ValueError("Publish checkout differs from the verified commit")
    subprocess.run(
        ["git", "merge-base", "--is-ancestor", revision, "refs/remotes/origin/main"],
        check=True,
    )
    package = tomllib.loads(git("show", f"{revision}:Cargo.toml"))["package"]
    if package["name"] != CRATE or package["version"] != match[1]:
        raise ValueError("Tag must match the kira-scio manifest at the selected commit")
    return revision, match[1]


def available(index, version):
    entries = [json.loads(line) for line in index.splitlines()]
    if not entries or any(
        not isinstance(entry, dict)
        or entry.get("name") != CRATE
        or not isinstance(entry.get("vers"), str)
        or not entry["vers"].strip()
        for entry in entries
    ):
        raise ValueError("Invalid crates.io index response")
    # A yanked version cannot be published again.
    return all(entry["vers"] != version for entry in entries)


def main():
    revision, version = resolve(
        os.environ["RELEASE_TAG"],
        os.environ.get("EXPECTED_REVISION"),
        publishing=os.environ.get("PUBLISHING") == "true",
    )
    index = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "3",
        "--max-time", "30", "--header", "Cache-Control: no-cache", INDEX,
    ])
    publish = available(index, version)
    print(f"Verified {CRATE} {version} at {revision}")
    if not publish:
        print("Version already exists on crates.io. Skipping publication.")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"revision={revision}", file=output)
        print(f"version={version}", file=output)
        print(f"available={str(publish).lower()}", file=output)


if __name__ == "__main__":
    main()
