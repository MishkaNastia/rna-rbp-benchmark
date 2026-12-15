"""Scoring of the HydraRNA context experiments on a small random model and fake slice stores.

Needs PyTorch and the CORAL clone (skipped without them); no HydraRNA, checkpoint or real data.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

import pandas as pd
from torch.testing import assert_close

from src.config import load_config
from src.coral_pipeline.loading import add_coral_repo

CFG = load_config("coral_hydra_rna_context", ["model.device=cpu"])
try:
    add_coral_repo(CFG.model.coral_repo)
    from src.coral_pipeline import hydra_rna_context_score as score
    from src.coral_pipeline.hydra_rna import RNAStateWriter, build_hydra_rna_coral
except Exception as error:  # noqa: BLE001 - any failure means the clone is unusable here
    pytest.skip(f"the CORAL clone is not importable: {error}", allow_module_level=True)

RNA_HIDDEN, PROTEIN_HIDDEN, CORAL_HIDDEN, SLICE = 8, 16, 48, 3
GENES = {"g1": "ACGTACGTAC", "g2": "TTACGTGG"}  # the three slices below all read ACG
CHECKPOINT = "hydra.pt"


def protein(*_args) -> dict[str, torch.Tensor]:
    """Saved states of a protein of 4 residues between ``<cls>`` and ``<eos>``."""
    return {
        "last_hidden_state": torch.randn(
            6, PROTEIN_HIDDEN, generator=torch.Generator().manual_seed(1)
        ),
        "input_ids": torch.arange(6),
        "attention_mask": torch.ones(6, dtype=torch.long),
        "special_tokens_mask": torch.tensor([1, 0, 0, 0, 0, 1]),
    }


def tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Three sites of one file (g1 at 1 and 5, g2 at 3) and their slices in two conditions."""
    sites = pd.DataFrame(
        {
            "site_id": ["s1", "s2", "s3"],
            "cell_line": "HepG2",
            "RBP": "AUH",
            "replicate": 1,
            "gene_id": ["g1", "g1", "g2"],
            "region_col": "intron",
            "label": [1, 0, 1],
            "pos_col": [1, 5, 3],
            "clip_index": [1, 1, 1],
            "gene_length": [10, 10, 8],
            "centre_base": ["C", "C", "A"],
            "centred": [True, True, True],
            "nearest_positive": [float("nan"), 4.0, float("nan")],
            "slice_id": ["g1:0", "g1:4", "g2:2"],
            "slice_start": [0, 4, 2],
            "eligible": True,
        }
    )
    rows = []
    for condition, inputs in {
        "window_3": {},
        "full_context": {"g1": (0, 10), "g2": (0, 8)},
    }.items():
        for site in sites.itertuples():
            start, length = inputs.get(site.gene_id, (site.slice_start, SLICE))
            state_id = f"{site.gene_id}:{start}+{length}:{site.slice_start}"
            rows.append(
                (condition, site.slice_id, state_id, site.gene_id, start, length, site.slice_start)
            )
    columns = [
        "condition",
        "slice_id",
        "state_id",
        "gene_id",
        "input_start",
        "input_length",
        "slice_start",
    ]
    return sites, pd.DataFrame(rows, columns=columns)


def write_stores(folder: Path, slices: pd.DataFrame, checkpoint: str = CHECKPOINT) -> dict:
    """Random slice states per condition; equal nucleotides share states only in ``window``."""
    generator, written = torch.Generator().manual_seed(2), {}
    for condition, rows in slices.groupby("condition"):
        description = {
            "checkpoint": checkpoint,
            "hidden_size": RNA_HIDDEN,
            "keep_special_tokens": False,
            "slice_length": SLICE,
        }
        by_sequence = {}
        with RNAStateWriter(folder / condition, description) as writer:
            writer.extra = {"input": {"genes_sha256": "x", "slices_sha256": "y"}}
            # as if g2's input had overflowed in float16 in full_context
            fallback = ["g2:0+8"] if condition == "full_context" else []
            writer.extra["encoding"] = {"bfloat16_fallback": fallback}
            for row in rows.itertuples():
                sequence = GENES[row.gene_id][row.slice_start : row.slice_start + SLICE]
                states = torch.randn(SLICE, RNA_HIDDEN, generator=generator)
                if condition == "window_3":  # same input nucleotides, same states
                    states = by_sequence.setdefault(sequence, states)
                writer.add(row.state_id, sequence, states)
                written[condition, row.state_id] = states.half().float()
    return written


def config(tmp_path: Path, *overrides: str):
    return load_config(
        "coral_hydra_rna_context",
        [
            f"paths.root={tmp_path}",
            "model.device=cpu",
            f"context.slice_length={SLICE}",
            "context.batch_size=2",
            *overrides,
        ],
    )


def test_scores_are_the_head_on_the_saved_slices_and_runs_are_reused(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(score, "load_protein_states", protein)
    torch.manual_seed(0)
    model = build_hydra_rna_coral(RNA_HIDDEN, PROTEIN_HIDDEN, CORAL_HIDDEN, 2).eval()
    sites, slices = tables()
    written = write_stores(tmp_path / "states", slices)
    stores = score.open_stores(tmp_path / "states", ["window_3", "full_context"], CHECKPOINT, SLICE)
    cfg = config(tmp_path)
    settings = {name: name for name in score.RESULT_SETTINGS}
    folder = score.score_unit(cfg, model, None, sites, slices, GENES, stores, settings)
    assert folder == Path(cfg.paths.coral_hydra_rna_context_dir) / "full_length/HepG2/AUH/rep1"

    states = protein()
    for condition in ("window_3", "full_context"):
        table = pd.read_parquet(folder / condition)
        assert table["site_id"].tolist() == ["s1", "s2", "s3"]
        assert table["slice_seq"].tolist() == ["ACG", "ACG", "ACG"]  # equal nucleotides
        ids = slices[slices["condition"] == condition].set_index("slice_id")["state_id"]
        assert table["state_id"].tolist() == ids.loc[sites["slice_id"]].tolist()
        rna = torch.stack([written[condition, i] for i in table["state_id"]])
        ones = torch.ones(3, SLICE, dtype=torch.long)
        with torch.inference_mode():
            logits = model.head(
                model.rna_encoder(rna, ones),
                ones,
                states["attention_mask"].expand(3, -1),
                states["last_hidden_state"].expand(3, -1, -1),
            )
        assert_close(torch.tensor(table["margin"].to_numpy()), logits[:, 1] - logits[:, 0])
        assert (table["rna_token_count"] == SLICE).all() and (
            table["protein_token_count"] == 4
        ).all()
        assert (
            len(table["protein_to_rna_profile"].iat[0]) == table["attention_heads"].iat[0] * SLICE
        )
        fallback = [False, False, condition == "full_context"]  # only the input listed as such
        assert table["bfloat16_fallback"].tolist() == fallback
    window, context = (pd.read_parquet(folder / c)["margin"] for c in ("window_3", "full_context"))
    # equal window states (scored in other batches: float32 rounding only), other contexts
    assert abs(window.iat[0] - window.iat[2]) < 1e-5 and abs(context.iat[0] - context.iat[2]) > 1e-3

    metadata = json.loads((folder / "metadata.json").read_text())
    assert metadata["positives"] == 2 and (folder / "complete.json").exists()
    assert score.score_unit(cfg, model, None, sites, slices, GENES, stores, settings) == folder
    other = {**settings, "checkpoint_sha256": "another"}
    with pytest.raises(ValueError, match="holds a run with other"):
        score.score_unit(cfg, model, None, sites, slices, GENES, stores, other)


def test_equal_slices_from_other_coordinates_are_kept_apart(tmp_path) -> None:
    _, slices = tables()
    write_stores(tmp_path / "states", slices)
    stores = score.open_stores(tmp_path / "states", ["window_3", "full_context"], CHECKPOINT, SLICE)
    report = score.identical_slices(slices, GENES, stores, SLICE)
    # three slices hold ACG: in window they are the same input, in context three surroundings
    assert report["window_3"]["groups"] == 1 and report["window_3"]["slices"] == 3
    assert report["window_3"]["identical_groups"] == 1
    assert report["full_context"]["identical_groups"] == 0
    assert report["full_context"]["min_max_abs_difference"] > 0


def test_a_store_of_another_encoder_or_length_is_refused(tmp_path) -> None:
    _, slices = tables()
    write_stores(tmp_path / "states", slices, checkpoint="other.pt")
    with pytest.raises(ValueError, match="was made with"):
        score.open_stores(tmp_path / "states", ["window_3"], CHECKPOINT, SLICE)
    with pytest.raises(ValueError, match="was made with"):
        score.open_stores(tmp_path / "states", ["window_3"], "other.pt", SLICE + 2)


def test_an_unfinished_store_is_refused(tmp_path) -> None:
    _, slices = tables()
    write_stores(tmp_path / "states", slices)
    manifest = tmp_path / "states/window_3/manifest.json"
    content = json.loads(manifest.read_text())
    del content["encoding"]  # what the writer leaves when the encoding stops with an error
    manifest.write_text(json.dumps(content))
    with pytest.raises(ValueError, match="unfinished"):
        score.open_stores(tmp_path / "states", ["window_3"], CHECKPOINT, SLICE)
