"""Tests of the extension to the other 48 RBPs (groups, configs; no data)."""

from __future__ import annotations

import pytest

from linear_probing import extension as X
from linear_probing.config import load_config


def test_extension_yaml_and_group_config():
    cfg = load_config()
    ext = X.load_extension(cfg)
    rbps = X.extension_rbps(ext)
    assert len(rbps) == 48 == len(set(rbps))
    assert sorted(ext["groups"]) == [0, 1, 2, 3]
    g = X.group_config(cfg, ext, 2)
    assert g["paths"]["sites_dir"].endswith("extension/sites/group_2")
    assert g["paths"]["embedding_dir"].endswith("extension/embeddings/group_2")
    assert cfg["paths"]["sites_dir"].endswith("linear_probing/sites")  # the original untouched
    assert X.group_of(ext, ext["groups"][3][0]) == 3
    with pytest.raises(KeyError):
        X.group_of(ext, "QKI")
    with pytest.raises(KeyError):
        X.group_config(cfg, ext, 9)


def test_check_groups():
    ext = {"groups": {0: ["A", "B"], 1: ["C"]}}
    X.check_groups(ext, ["A", "B", "C", "D"], ["D"])
    with pytest.raises(ValueError, match="missing"):
        X.check_groups(ext, ["A", "B", "C", "D", "E"], ["D"])
    with pytest.raises(ValueError, match="more than one"):
        X.check_groups({"groups": {0: ["A", "B"], 1: ["B", "C"]}}, ["A", "B", "C"], [])


def test_balanced_groups():
    sizes = {"a": 10, "b": 9, "c": 5, "d": 4, "e": 1}
    groups = X.balanced_groups(sizes, 2)
    assert sorted(r for g in groups for r in g) == sorted(sizes)
    totals = [sum(sizes[r] for r in g) for g in groups]
    assert max(totals) - min(totals) <= 1
    assert groups == [["a", "d", "e"], ["b", "c"]]


def test_build_group_table_uses_the_given_rbps(monkeypatch):
    from linear_probing import sites

    seen = {}

    def fake_build(cfg):
        drawn = sites.draw_rbps(["A", "B", "C"], 99, 0)
        seen["drawn"] = drawn
        return sites.SiteTable(
            sites=None,
            report=None,
            balance=None,
            sources=None,
            overlaps=None,
            selection={"method": "draw", "selected": drawn},
            checks={},
            inputs={},
            table_hash="h",
            disrupted=[],
        )

    monkeypatch.setattr(sites, "build_site_table", fake_build)
    table = X.build_group_table({}, ["C", "A"])
    assert seen["drawn"] == ["A", "C"]
    assert table.selection["selected"] == ["A", "C"] and table.selection["seed"] is None
    assert sites.draw_rbps is not None and sites.draw_rbps.__name__ == "draw_rbps"
    with pytest.raises(ValueError, match="not eligible"):
        X.build_group_table({}, ["Z"])
