"""Download and verify the model assets listed in conf/checkpoints.json.

    python scripts/download_weights.py --list
    python scripts/download_weights.py --experiment music          # what one experiment needs
    python scripts/download_weights.py --model coral_rna_fm        # single assets (repeatable)
    python scripts/download_weights.py --trained-only              # only our trained heads
    python scripts/download_weights.py                             # everything

Files go to $RNA_BENCHMARK_ROOT (default ~/rna_benchmark) at the manifest's 'dest'. A file whose
SHA-256 already matches is not fetched again; a mismatching file is reported, never overwritten.
Needs Python >= 3.11 and curl; Hugging Face entries need `huggingface_hub`, Google Drive entries
`gdown`, Git entries `git`.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

MANIFEST = Path(__file__).resolve().parents[1] / "conf" / "checkpoints.json"


def load():
    manifest = json.loads(MANIFEST.read_text())
    return {
        e["name"]: e | {"trained": kind == "trained"}
        for kind in ("trained", "pretrained")
        for e in manifest[kind]
    }


def verified(path, digest):
    if not path.exists():
        return False
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {path}. Move the damaged file aside and rerun.")
    return True


def curl(url, path):
    subprocess.run(
        ["curl", "-fsSL", "--retry", "3", "--connect-timeout", "30", "-o", str(path), url],
        check=True,
    )


def fetch_file(entry, dest):
    """Fetch a single file to a temporary name, check it, then move it into place."""
    source = entry["source"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        part = Path(tmp) / dest.name
        if source["type"] == "url":
            curl(source["url"], part)
        elif source["type"] == "drive":
            import gdown

            gdown.download(id=source["id"], output=str(part))
        elif source["type"] == "hf_file":
            if "PENDING" in (source["repo"], source["revision"]):
                raise FileNotFoundError(
                    f"{entry['name']} is not published yet (see README.md). Authorized lab members "
                    f"can copy it from the lab store; expected SHA-256 {entry['sha256']}."
                )
            from huggingface_hub import hf_hub_download

            shutil.copy(
                hf_hub_download(source["repo"], source["path"], revision=source["revision"]), part
            )
        if not verified(part, entry["sha256"]):
            raise FileNotFoundError(f"Download of {entry['name']} produced no file")
        part.replace(dest)


def clone(source, dest):
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://github.com/{source['repo']}.git"
        subprocess.run(["git", "clone", "--no-checkout", url, str(dest)], check=True)
        subprocess.run(
            ["git", "-C", str(dest), "checkout", "--detach", source["revision"]], check=True
        )
    head = subprocess.check_output(["git", "-C", str(dest), "rev-parse", "HEAD"], text=True).strip()
    if head != source["revision"]:
        raise ValueError(f"{dest} is at {head}, expected {source['revision']}. Use a fresh --root.")


def unpack(entry, root, archives):
    """Extract a Zenodo archive and check the listed members (or the entry's own file)."""
    source = entry["source"]
    folder = root / source["folder"]
    members = source.get("members") or {
        str(Path(entry["dest"]).relative_to(source["folder"])): entry["sha256"]
    }
    if all(verified(folder / m, h) for m, h in members.items()):
        return
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        archive = archives / source["file"] if archives else Path(tmp) / source["file"]
        if not archive.exists():
            try:
                curl(
                    f"https://zenodo.org/records/{source['record']}/files/{source['file']}", archive
                )
            except subprocess.CalledProcessError as error:
                raise FileNotFoundError(
                    f"Zenodo refused {source['file']} (it sometimes answers HTTP 403 to scripts). "
                    f"Download it in a browser from https://zenodo.org/records/{source['record']} "
                    "and rerun with --archives <folder containing it>."
                ) from error
        stage = Path(tmp) / "x"
        with tarfile.open(archive) as tar:
            tar.extractall(stage, filter="data")
        for m, h in members.items():
            if not verified(stage / m, h):
                raise FileNotFoundError(f"{m} missing from {source['file']}")
        folder.mkdir(parents=True, exist_ok=True)
        for item in stage.iterdir():
            if (folder / item.name).exists():
                shutil.copytree(item, folder / item.name, dirs_exist_ok=True)
            else:
                shutil.move(item, folder / item.name)


def install(entry, root, archives):
    source, dest = entry["source"], root / entry["dest"]
    kind = source["type"]
    if kind == "git":
        clone(source, dest)
    elif kind == "zenodo":
        unpack(entry, root, archives)
    elif kind == "hf_snapshot":
        from huggingface_hub import snapshot_download

        snapshot_download(
            source["repo"],
            revision=source["revision"],
            cache_dir=dest,
            allow_patterns=source.get("allow"),
        )
    elif not verified(dest, entry["sha256"]):
        print("Fetching", entry["name"], "->", dest, flush=True)
        fetch_file(entry, dest)


def main():
    entries = load()
    experiments = sorted({x for e in entries.values() for x in e["experiments"]})
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--root", type=Path, default=os.getenv("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark")
    )
    parser.add_argument("--experiment", action="append", choices=experiments)
    parser.add_argument("--model", action="append", choices=sorted(entries))
    parser.add_argument("--trained-only", action="store_true", help="only our trained checkpoints")
    parser.add_argument(
        "--archives", type=Path, help="folder with manually downloaded Zenodo archives"
    )
    parser.add_argument("--list", action="store_true", help="print the manifest and exit")
    args = parser.parse_args()

    if args.list:
        for name, e in entries.items():
            print(
                f"{name:20} {'trained' if e['trained'] else 'upstream':8} "
                f"{','.join(e['experiments']):26} {e['source']['type']}"
            )
        return
    chosen = [
        e
        for name, e in entries.items()
        if (not args.model or name in args.model)
        and (not args.experiment or set(args.experiment) & set(e["experiments"]))
        and (not args.trained_only or e["trained"])
    ]
    if args.model and args.experiment:
        parser.error("use --model or --experiment, not both")
    root = args.root.expanduser().resolve()
    if not chosen:
        parser.error("No assets match the requested selection")
    root.mkdir(parents=True,exist_ok=True)
    # Repositories first: some files are placed inside a clone.
    failed = []
    for entry in sorted(chosen, key=lambda e: e["source"]["type"] != "git"):
        try:
            install(entry, root, args.archives)
        except (OSError, ValueError, tarfile.TarError, subprocess.CalledProcessError, ImportError) as error:
            failed.append(entry["name"])
            print(f"Could not install {entry['name']}: {error}", flush=True)
    print(f"Verified {len(chosen) - len(failed)} of {len(chosen)} assets in {root}")
    if failed:
        raise SystemExit(f"Missing: {', '.join(failed)}")


if __name__ == "__main__":
    main()
