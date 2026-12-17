"""Compare generated outputs with the reviewed reference files without updating them."""
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ["cohort.json", "markers.tsv", "sensitivity.tsv", "overview.svg"]


def verify():
    build, expected = ROOT / "build", ROOT / "results"
    mismatches = [name for name in REFERENCE if (build / name).read_bytes() != (expected / name).read_bytes()]
    html_hash = sha256((build / "explore.html").read_bytes()).hexdigest()
    if html_hash != (expected / "explore.sha256").read_text().strip():
        mismatches.append("explore.html")
    if mismatches:
        sys.exit("Results differ from reference files in results/ — " + ", ".join(mismatches))
    print("All five outputs match the reference results.")


if __name__ == "__main__":
    verify()
