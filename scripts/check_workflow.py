"""Exercise Snakemake in a disposable copy so existing outputs stay intact."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = ("cohort.json", "markers.tsv", "sensitivity.tsv", "overview.svg", "explore.html")


def replay(folder):
    """Verify all five artifacts after each invocation and record file write times."""
    cache = folder / ".cache"
    env = dict(os.environ, HOME=str(cache / "home"), XDG_CACHE_HOME=str(cache))
    subprocess.run([sys.executable, "-m", "snakemake", "--cores", "2", "--quiet"],
                   cwd=folder, check=True, env=env)
    subprocess.run([sys.executable, "scripts/verify.py"], cwd=folder, check=True)
    return {name: (folder / "build" / name).stat().st_mtime_ns for name in OUTPUTS}


def check():
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for directory in ("config", "data", "results", "scripts", "src"):
            shutil.copytree(ROOT / directory, work / directory, ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copy2(ROOT / "Snakefile", work)
        initial = replay(work)
        if replay(work) != initial:
            raise RuntimeError("An unchanged workflow rewrote outputs")
        for missing in ("overview.svg", "explore.html"):
            (work / "build" / missing).unlink()
            current = replay(work)
            if any(current[f] != initial[f] for f in OUTPUTS if f != missing):
                raise RuntimeError(f"Recovering {missing} rewrote unrelated outputs")
            initial = current
    print("Clean build, unchanged rerun and selective recovery passed.")


if __name__ == "__main__":
    check()
