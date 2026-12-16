"""The failure analysis's config composes from its own folder with the shared groups of conf/."""

import pytest

from appendix.failure_analysis import CONF_DIR, STAGES, run_stage
from src.config import load_config


def test_failure_analysis_holds_only_its_settings() -> None:
    """The unify stage's runs and subsets are consistent, and every arm names its training set.

    The baseline stage compares and draws only runs of its subset.
    """
    from appendix.failure_analysis.unify import runs, subsets

    cfg = load_config("failure_analysis", config_dir=CONF_DIR)
    assert set(cfg) == {
        "paths",
        "data",
        "stage",
        "unify",
        "baseline",
        "similarity",
        "site_features",
        "features",
        "pairs",
    }
    ids = [run.id for run in runs(cfg)]
    assert len(ids) == len(set(ids)) == 8
    assert subsets(cfg)["all_runs"] == ids
    p = cfg.pairs  # P5: stage-8 encoders and the window-length runs are analysed runs
    assert len(p.rna_native) == 2
    assert {p.dnabert2, *p.rna_native, *p.reference, *p.lengths} <= set(ids)
    assert set(p.model.interactions) <= {*p.model.continuous, *p.model.protein, "region"}
    assert {run.arm for run in runs(cfg) if run.length == 1001} == set(cfg.unify.arms)
    for name, arm in cfg.unify.arms.items():
        assert {"split", "fold", "files", "epoch_selection"} <= set(arm.training), name
        assert "{length}" in arm.dir or len(arm.lengths) == 1, name
    assert cfg.paths.failure_analysis_dir.endswith("/results/failure_analysis")
    assert cfg.unify.arms.pretrained_dnabert2.reference_checkpoint == (
        cfg.paths.models.coral.checkpoint
    )
    b = cfg.baseline
    analysed = subsets(cfg)[b.subset]
    assert set(analysed) == set(ids)
    assert set(subsets(cfg)[b.sensitivity_subset]) <= set(analysed)
    for family, pairs in b.comparisons.items():
        for a, c in pairs:
            assert a in analysed and c in analysed and a != c, family
    figure_runs = [*b.figures.encoders, *b.figures.reference, *b.figures.lengths]
    assert set(figure_runs) <= set(analysed)
    assert set(figure_runs) <= set(b.figures.labels)
    assert b.threshold == 0.0  # the original rule; no threshold is tuned on the test sites


@pytest.mark.parametrize("stage", STAGES)
def test_every_failure_stage_runs_its_own_function(
    stage: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    ran = []
    monkeypatch.setattr(f"appendix.failure_analysis.{stage}.{stage}", lambda cfg: ran.append(stage))
    run_stage(load_config("failure_analysis", [f"stage={stage}"], config_dir=CONF_DIR))
    assert ran == [stage]


def test_an_unknown_failure_stage_is_refused() -> None:
    with pytest.raises(ValueError, match="choose one of"):
        run_stage(load_config("failure_analysis", ["stage=combine"], config_dir=CONF_DIR))
