"""Check unzipped structures against the sha256 values Member 3 recorded when scoring.

The structure sets live on the Drive rather than in git (data/ is gitignored), so the copy on any
one machine is not guaranteed to be the copy the scores were computed from. Member 3's
run_metadata.json stores a sha256 per input PDB; this compares them.

    python scripts/verify_structures.py
    python scripts/verify_structures.py --metadata results/member3/chimera_full/run_metadata.json
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--metadata", default="results/member3/run_metadata.json",
                    help="run_metadata.json holding input_sha256")
parser.add_argument("--root", default=".", help="repository root the recorded paths are relative to")
args = parser.parse_args()

root = Path(args.root).resolve()
recorded = json.loads(Path(args.metadata).read_text())["input_sha256"]

missing, mismatched, ok = [], [], 0
for relative, expected in sorted(recorded.items()):
    path = root / relative
    if not path.exists():
        missing.append(relative)
        continue
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        mismatched.append(relative)
    else:
        ok += 1

print(f"{args.metadata}: {ok}/{len(recorded)} match")
for label, items in (("missing", missing), ("CHANGED", mismatched)):
    if items:
        print(f"\n{len(items)} {label}:")
        for item in items[:10]:
            print(f"  {item}")
        if len(items) > 10:
            print(f"  ... and {len(items) - 10} more")

if mismatched:
    print("\nChanged files are not the ones Member 3 scored; re-download before running the baseline.")
sys.exit(1 if (missing or mismatched) else 0)
