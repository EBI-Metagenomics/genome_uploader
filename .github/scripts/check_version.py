#!/usr/bin/env python3
"""
Checks the version in pyproject.toml.

  check_version.py --tag v3.1.2
      Release mode: fails if pyproject.toml version != tag (leading "v" ignored).

  check_version.py --latest-tag
      PR mode: warns (does not fail) if pyproject.toml version is not newer than
      the latest vX.Y.Z git tag, i.e. it has not been bumped since the last release.
"""

import argparse
import re
import subprocess
import sys
import tomllib
from pathlib import Path

PYPROJECT = Path(__file__).resolve().parents[2] / "pyproject.toml"
VERSION_RE = re.compile(r"^v?(\d+)\.(\d+)\.(\d+)$")


def parse(version: str) -> tuple[int, int, int]:
    match = VERSION_RE.match(version.strip())
    if not match:
        sys.exit(f"::error::'{version}' is not a X.Y.Z version")
    return tuple(int(part) for part in match.groups())


def latest_tag() -> str | None:
    tags = subprocess.run(["git", "tag", "--list", "v*"], capture_output=True, text=True, check=True).stdout.split()
    tags = [t for t in tags if VERSION_RE.match(t)]
    return max(tags, key=parse) if tags else None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--tag", help="Release tag that must match the pyproject.toml version")
    mode.add_argument("--latest-tag", action="store_true", help="Warn if version is not newer than the latest git tag")
    args = parser.parse_args()

    version = tomllib.loads(PYPROJECT.read_text())["project"]["version"]

    if args.tag:
        if parse(args.tag) != parse(version):
            # failing (return exit_code = 1)
            sys.exit(
                f"::error file=pyproject.toml::Release tag {args.tag} does not match pyproject.toml version {version}. "
                "Bump the version in pyproject.toml, then recreate the release."
            )
        print(f"pyproject.toml version {version} matches release tag {args.tag}")
        return

    tag = latest_tag()
    if tag is None:
        print("No release tags found, nothing to compare against")
    elif parse(version) <= parse(tag):
        print(
            f"::warning file=pyproject.toml::pyproject.toml version {version} is not newer than the latest release {tag}. "
            "If this PR is going into a release, bump the version."
        )
    else:
        print(f"pyproject.toml version {version} is newer than the latest release {tag}")


if __name__ == "__main__":
    main()
