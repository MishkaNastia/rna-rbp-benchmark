"""Smoke tests of the integrated MuSIC model (needs torch; run in the MuSIC environment).

Set RNA_BENCHMARK_ROOT to also load the three published checkpoints from
$RNA_BENCHMARK_ROOT/checkpoints/music/<model>/model_best.pth.
"""

import os
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

# isort: off
# src.music puts external/music on sys.path before the upstream import.
import src.music  # noqa: F401
from model_code.model import MuSIC
# isort: on

CHECKPOINTS = {"gpool_5k": "gpool", "centre_5k": "centre", "centre_20k": "centre"}


def batch(b=3, lp=17):
    rna = torch.randn(b, 201, 1282)  # 201 nt x (RiNALMo-giga 1,280 + 2 RNAfold channels)
    protein = torch.randn(b, lp, 1024)  # ProtT5 residues
    mask = torch.zeros(b, lp, dtype=torch.bool)
    mask[0, 10:] = True  # first protein is shorter: padded residues are masked
    return rna, protein, mask


@pytest.mark.parametrize("readout", ["gpool", "centre"])
def test_forward_shape(readout):
    model = MuSIC(dim=1024, n_heads=8, readout=readout).eval()
    with torch.no_grad():
        out = model(*batch())
    assert out.shape == (3, 1)
    assert torch.isfinite(out).all()


def test_centre_readout_reacts_to_the_centre_nucleotide():
    torch.manual_seed(0)
    rna, protein, mask = batch()
    shifted = rna.clone()
    shifted[:, 100, :] += 5.0
    model = MuSIC(dim=1024, readout="centre").eval()
    with torch.no_grad():
        delta = (model(rna, protein, mask) - model(shifted, protein, mask)).abs().max()
    assert delta > 1e-6


@pytest.mark.skipif("RNA_BENCHMARK_ROOT" not in os.environ, reason="needs the checkpoints")
@pytest.mark.parametrize("name,readout", CHECKPOINTS.items())
def test_published_checkpoint_loads(name, readout):
    path = Path(os.environ["RNA_BENCHMARK_ROOT"]) / "checkpoints/music" / name / "model_best.pth"
    state = torch.load(path, map_location="cpu", weights_only=True)
    model = MuSIC(dim=1024, readout=readout).eval()
    model.load_state_dict(state, strict=True)
    with torch.no_grad():
        out = torch.sigmoid(model(*batch()))
    assert ((out >= 0) & (out <= 1)).all()
