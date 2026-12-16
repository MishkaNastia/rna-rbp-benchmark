from __future__ import annotations

import pytest

from appendix.heterogeneity import CONF_DIR, STAGES, run_stage
from appendix.heterogeneity.hypotheses import CATEGORICAL_HYPOTHESES, HYPOTHESES
from appendix.heterogeneity.rbp_level import CATEGORICAL
from src.config import load_config


def test_heterogeneity_holds_only_its_settings() -> None:
    cfg = load_config("heterogeneity", config_dir=CONF_DIR)
    assert set(cfg) == {"paths", "data", "fold", "heterogeneity"}


def test_the_outputs_live_under_the_results_directory() -> None:
    cfg = load_config("heterogeneity", config_dir=CONF_DIR)
    assert cfg.paths.heterogeneity_dir == f"{cfg.paths.results_dir}/heterogeneity"
    for folder in ("data", "tables", "figures"):
        assert cfg.paths[f"heterogeneity_{folder}_dir"] == (
            f"{cfg.paths.heterogeneity_dir}/{folder}"
        )


def test_the_saved_results_settings() -> None:
    """The seed and the replicate counts of the run that produced the saved tables."""
    settings = load_config("heterogeneity", config_dir=CONF_DIR).heterogeneity
    assert settings.seed == 20261213
    assert settings.n_boot == settings.n_perm == 10000
    assert settings.partial_n_boot == settings.n_boot // 10
    assert list(settings.ci_percentiles) == [2.5, 97.5]
    assert settings.tertiles == len(settings.tertile_labels) == 3


def test_every_run_names_its_training_fold() -> None:
    settings = load_config("heterogeneity", config_dir=CONF_DIR).heterogeneity
    runs = {*settings.primary_runs, *settings.length_runs}
    assert len(settings.primary_runs) == 4
    assert runs <= set(settings.fold_of_run)
    assert set(settings.fold_of_run.values()) == {"fold1596_train_val", "fold256_train"}


def test_the_embedding_stage_reads_the_fold_of_the_frozen_arms() -> None:
    cfg = load_config("heterogeneity", config_dir=CONF_DIR)
    assert cfg.fold.number == 256
    assert cfg.fold.protein_states.endswith("_fold_256_esm2_states.pt")
    assert {
        run for run, fold in cfg.heterogeneity.fold_of_run.items() if fold == "fold256_train"
    } == {run for run in cfg.heterogeneity.primary_runs if run.startswith("frozen_")}


def test_every_hypothesis_names_a_variable_and_its_confounders() -> None:
    variables = {feature for feature, *_ in HYPOTHESES}
    assert len(variables) == len(HYPOTHESES)  # no variable is tested twice
    for feature, block, hypothesis, rationale, controls, existing in HYPOTHESES:
        assert block and hypothesis and rationale and existing, feature
        assert controls and feature not in controls, feature
    assert set(CATEGORICAL_HYPOTHESES) == set(CATEGORICAL)


@pytest.mark.parametrize("stage", STAGES)
def test_every_stage_runs_its_own_function(stage: str, monkeypatch: pytest.MonkeyPatch) -> None:
    ran = []
    monkeypatch.setattr(
        f"appendix.heterogeneity.{STAGES[stage]}.{stage}", lambda cfg: ran.append(stage)
    )
    run_stage(load_config("heterogeneity", [f"heterogeneity.stage={stage}"], config_dir=CONF_DIR))
    assert ran == [stage]


def test_an_unknown_stage_is_refused() -> None:
    with pytest.raises(ValueError, match="choose one of"):
        run_stage(load_config("heterogeneity", ["heterogeneity.stage=all"], config_dir=CONF_DIR))
