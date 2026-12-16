"""Install selected benchmark assets outside the checkout. Requires Python 3.13, curl and Git."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

CONF = Path(__file__).resolve().parents[1] / "conf"
RELEASE = "https://github.com/MishkaNastia/rna-rbp-benchmark/releases/download/weights-v1"
HEADS = {
    "coral_rna_fm": "rna_fm",
    "frozen_dnabert2_coral": "dnabert2",
    "frozen_rinalmo_mega_coral": "rinalmo_mega",
    "coral_hydra_rna": "hydra_rna",
}
HF = {
    "rna_fm": ("multimolecule/rnafm", "7d6e73ad3b48e042b378f9a788a56ccb4d573a27"),
    "rinalmo_mega": ("multimolecule/rinalmo-mega", "5e3a682eb856148fe81f12a25301962c9ffaf0ed"),
    "esm2": ("facebook/esm2_t30_150M_UR50D", "a695f6045e2e32885fa60af20c13cb35398ce30c"),
}
ARCHIVES = {
    "coral": ("24465806", "coral-epoch-9.tar.gz", "checkpoints"),
    "splits": ("24466337", "coral-benchmarks.tar.gz", "data"),
}


def manifest(name):
    return {
        Path(p): h
        for h, p in (row.split() for row in (CONF / f"{name}.sha256").read_text().splitlines())
    }


def verified(path, digest):
    if not path.exists():
        return False
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(
                f"SHA-256 mismatch for {path}. Move the damaged file aside before retrying."
            )
    return True


def fetch(url, path):
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--retry",
            "3",
            "--connect-timeout",
            "30",
            "--speed-time",
            "90",
            "--speed-limit",
            "100",
            "-o",
            str(path),
            url,
        ],
        check=True,
    )


def install(url, path, digest):
    if verified(path, digest):
        return
    print("Fetching", path, flush=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        part = Path(tmp) / path.name
        if url.startswith("drive:"):
            import gdown

            gdown.download(id=url.split(":")[1], output=str(part))
        else:
            fetch(url, part)
        if not verified(part, digest):
            raise FileNotFoundError(path)
        part.replace(path)


def clone(path, repo, revision):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["git", "clone", "--no-checkout", f"https://github.com/{repo}.git", str(path)],
            check=True,
        )
        subprocess.run(["git", "-C", str(path), "checkout", "--detach", revision], check=True)
    if (
        subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
        != revision
    ):
        raise ValueError(f"Expected {revision} in {path}. Use a fresh --root.")


def unpack(base, model, local):
    record, name, folder = ARCHIVES[model]
    hashes = {p: h for p, h in manifest("upstream").items() if p.parts[0] == folder}
    if all(verified(base / p, h) for p, h in hashes.items()):
        return
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        stage = Path(tmp)
        archive = local / name if local else stage / name
        if not archive.exists():
            fetch(f"https://zenodo.org/records/{record}/files/{name}", stage / name)
            archive = stage / name
        with tarfile.open(archive) as tar:
            tar.extractall(stage / folder, filter="data")
        for p, h in hashes.items():
            if not verified(stage / p, h):
                raise FileNotFoundError(p)
        for src in (stage / folder).iterdir():
            dest = base / folder / src.name
            if dest.exists():
                raise FileExistsError(f"Move incomplete {dest} aside before retrying.")
        (base / folder).mkdir(exist_ok=True)
        for src in (stage / folder).iterdir():
            shutil.move(src, base / folder / src.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=os.getenv("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark")
    )
    parser.add_argument("--archives", type=Path, help="Directory containing local Zenodo tarballs")
    parser.add_argument("--trained-only", action="store_true")
    choices = sorted({*HEADS.values(), *HF, *ARCHIVES})
    parser.add_argument("--model", action="append", choices=choices)
    args = parser.parse_args()
    root = args.root.expanduser().resolve()
    models = set(args.model or choices)
    if args.trained_only and not models.intersection(HEADS.values()):
        parser.error("No trained head for this selection")
    for p, h in manifest("checkpoints").items():
        if HEADS[p.parts[1]] in models:
            install(f"{RELEASE}/{p.parts[1]}-{p.name}", root / p, h)
    if args.trained_only:
        return
    if models.intersection({"dnabert2", *ARCHIVES}):
        base = root / "Models/Coral"
        clone(base, "MarioCatalano99/Coral", "2ad656c8b4cb85697920d9241c2baa43a7a39357")
        if "dnabert2" in models:
            p = Path("DNABERT-2-117M/pytorch_model.bin")
            install(
                "https://huggingface.co/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin",
                base / p,
                manifest("upstream")[p],
            )
        for model in sorted(models.intersection(ARCHIVES)):
            unpack(base, model, args.archives)
    if "hydra_rna" in models:
        base = root / "Models/HydraRNA"
        clone(base, "GuipengLi/HydraRNA", "2a3f5a26ec8963df6d34190abae4441d2bde4fa3")
        install(
            "drive:1NPMhRF5IFDyAkk_X8oA3DhSToh6HTIRM",
            base / "weights/HydraRNA_model.pt",
            "2e04d134840df546a0eb5396b6a0ff8fd52b3d4b7daf8713f1ac641e0dbf87ff",
        )
    for model in sorted(models.intersection(HF)):
        from huggingface_hub import snapshot_download

        repo, rev = HF[model]
        snapshot_download(
            repo, revision=rev, cache_dir=root / "protein_embedding/huggingface_cache/hub"
        )
    print("Verified benchmark files in", root)


if __name__ == "__main__":
    main()
