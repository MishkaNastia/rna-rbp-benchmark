from pathlib import Path

from hydra import compose, initialize_config_dir

CONF_DIR = str(Path(__file__).resolve().parents[1] / "conf")


def test_default_config_composes():
    with initialize_config_dir(version_base="1.3", config_dir=CONF_DIR):
        cfg = compose(config_name="config")
    assert cfg.model.name == "baseline"
    assert cfg.data.batch_size == 64


def test_experiment_override():
    with initialize_config_dir(version_base="1.3", config_dir=CONF_DIR):
        cfg = compose(config_name="config", overrides=["+experiment=example"])
    assert cfg.seed == 0
    assert cfg.data.batch_size == 32
    assert cfg.model.hidden_dim == 256
