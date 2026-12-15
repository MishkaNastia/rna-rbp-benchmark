"""The extension to the other 48 HepG2 RBPs (``conf/probing/extension.yaml``).

Same protocol as the first 15; this module only supplies the RBPs and the folders. Each group of
RBPs gets its own site table, built by :func:`src.probing.sites.build_site_table` with the
group's RBPs in place of the random draw (:func:`build_group_table`), and its own embedding
folder. Python 3.9-safe, as the HydraRNA environment imports it.
"""

from __future__ import annotations

import copy
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import yaml

EXTENSION_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "extension.yaml"


def load_extension(cfg: Mapping[str, Any], path: str | Path = EXTENSION_FILE) -> dict[str, Any]:
    """Read ``extension.yaml``; paths get the config's paths filled in, ``{group}`` kept."""
    with open(path, encoding="utf-8") as handle:
        ext = yaml.safe_load(handle)
    ext["groups"] = {int(k): list(v) for k, v in ext["groups"].items()}
    values = {**cfg["paths"], "group": "{group}"}
    ext["paths"] = {key: value.format(**values) for key, value in ext["paths"].items()}
    return ext


def extension_rbps(ext: Mapping[str, Any]) -> list[str]:
    """All RBPs of the extension, sorted."""
    return sorted(rbp for rbps in ext["groups"].values() for rbp in rbps)


def group_of(ext: Mapping[str, Any], rbp: str) -> int:
    """The group an RBP of the extension belongs to."""
    for group, rbps in ext["groups"].items():
        if rbp in rbps:
            return group
    raise KeyError(f"{rbp} is not in the extension")


def group_config(cfg: Mapping[str, Any], ext: Mapping[str, Any], group: int) -> dict[str, Any]:
    """A copy of the config whose site table and embeddings are those of one group."""
    if group not in ext["groups"]:
        raise KeyError(f"no group {group}; groups are {sorted(ext['groups'])}")
    out = copy.deepcopy(dict(cfg))
    for key in ("sites_dir", "embedding_dir"):
        out["paths"][key] = ext["paths"][key].format(group=group)
    return out


def check_groups(ext: Mapping[str, Any], eligible: Sequence[str], selected: Sequence[str]) -> None:
    """Stop unless the groups hold every eligible, not yet selected RBP exactly once."""
    listed = [rbp for rbps in ext["groups"].values() for rbp in rbps]
    expected = sorted(set(eligible) - set(selected))
    problems = []
    if len(listed) != len(set(listed)):
        problems.append("an RBP is in more than one group")
    if sorted(set(listed)) != expected:
        extra, absent = sorted(set(listed) - set(expected)), sorted(set(expected) - set(listed))
        problems.append(f"not eligible or already selected: {extra}; missing: {absent}")
    if problems:
        raise ValueError("extension groups: " + "; ".join(problems))


def balanced_groups(sizes: Mapping[str, int], n: int) -> list[list[str]]:
    """Split RBPs into ``n`` groups of about equal total size (greedy, largest first).

    Each RBP, largest first (ties by name), goes to the group with the smallest total (ties:
    fewer RBPs, then the lower group number). Each group is returned sorted.
    """
    groups: list[list[str]] = [[] for _ in range(n)]
    totals = [0] * n
    for rbp in sorted(sizes, key=lambda name: (-sizes[name], name)):
        target = min(range(n), key=lambda k: (totals[k], len(groups[k]), k))
        groups[target].append(rbp)
        totals[target] += sizes[rbp]
    return [sorted(group) for group in groups]


def build_group_table(cfg: Mapping[str, Any], rbps: Sequence[str]) -> Any:
    """The site table of the given RBPs, by exactly the first 15's code and rules.

    :func:`src.probing.sites.build_site_table` is run with its random draw replaced by the
    given RBPs (each must be eligible there); everything else (window checks, source hashes,
    gene disjointness, the alphabet filter, balance measures) is unchanged. The selection
    record says how the RBPs were chosen.
    """
    from unittest import mock

    from src.probing import sites

    chosen = sorted(rbps)

    def explicit(eligible: Sequence[str], n: int, seed: int) -> list[str]:
        missing = sorted(set(chosen) - set(eligible))
        if missing:
            raise ValueError(f"not eligible for a site table: {missing}")
        return list(chosen)

    with mock.patch.object(sites, "draw_rbps", explicit):
        table = sites.build_site_table(cfg)
    table.selection.update(
        {
            "method": "explicit list: a group of conf/probing/extension.yaml",
            "seed": None,
            "n": len(chosen),
            "drawn_order": chosen,
            "selected": chosen,
        }
    )
    return table
