#!/usr/bin/env python3
"""Install the frozen encoders and cached inference into a pinned CORAL checkout."""
import argparse
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OVERLAY = ROOT / "rna_fm_overlay"
UPSTREAM = "2ad656c8b4cb85697920d9241c2baa43a7a39357"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coral-repo", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    repo = args.coral_repo.resolve()
    git = ["git", "-C", str(repo)]
    if subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip() != UPSTREAM:
        parser.error(f"Use a fresh CORAL checkout at {UPSTREAM}")
    patch = git + ["apply", str(ROOT / "cached_inference.patch")]
    installed = subprocess.run(patch + ["--reverse", "--check"], stderr=subprocess.DEVNULL).returncode == 0
    if not installed:
        subprocess.run(patch + ["--check"], check=True)
    files = {p.relative_to(OVERLAY): p for p in OVERLAY.rglob("*")
             if p.is_file() and p.suffix in {".py", ".sbatch", ".yml"}}
    for name in ("predict_window_attention_profiles.py", "analyze_attention_site_localization.py"):
        files[Path("scripts") / name] = ROOT / name
    for relative, source in files.items():
        dest = repo / relative
        if dest.exists() and dest.read_bytes() != source.read_bytes():
            parser.error(f"Conflicting local file {dest}. Install into a fresh checkout.")
    print(f"Checked {len(files)} overlay files and cached inference patch")
    if args.dry_run:
        return
    if not installed:
        subprocess.run(patch, check=True)
    for relative, source in files.items():
        dest = repo / relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists():
            shutil.copy2(source, dest)


if __name__ == "__main__":
    main()
