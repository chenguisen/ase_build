"""Aggregate the five per-version pre-rotation records into a compact summary."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "revision" / "data"


def main():
    out = {}
    for version in ("109", "110", "111", "112", "1100"):
        payload = json.loads((DATA / f"prerotation_abtem{version}.json").read_text(encoding="utf-8"))
        out[payload["abtem_version"]] = payload["summary"]
    (DATA / "prerotation_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("saved", DATA / "prerotation_summary.json")


if __name__ == "__main__":
    main()
