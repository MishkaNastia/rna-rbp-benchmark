"""Unit tests for the RiNALMo Mega source adapter without network access."""

import importlib.util
from pathlib import Path

import torch
from torch import nn


MODULE_PATH = Path(__file__).resolve().parents[1] / "src" / "coral" / "rinalmo_hf.py"
SPEC = importlib.util.spec_from_file_location("rinalmo_hf", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
HuggingFaceRiNALMoSource = MODULE.HuggingFaceRiNALMoSource


class Backbone(nn.Module):
    def __init__(self):
        super().__init__()
        self.config = type("Config", (), {"hidden_size": 640})()

    def forward(self, input_ids, attention_mask):
        return type("Output", (), {"last_hidden_state": torch.ones(input_ids.shape[0], input_ids.shape[1], 640)})()


class Tokenizer:
    def __call__(self, sequences, **kwargs):
        assert sequences == ["AUGC"]
        assert kwargs["padding"] is True and kwargs["truncation"] is False
        return {"input_ids": torch.ones(1, 6, dtype=torch.long), "attention_mask": torch.ones(1, 6, dtype=torch.long)}


def test_adapter_normalizes_tokenizer_and_backbone_interfaces():
    source = HuggingFaceRiNALMoSource(Backbone(), Tokenizer())
    encoded = source.tokenize(["AUGC"], padding=True, truncation=False)
    output = source(**encoded)
    assert source.output_dim() == 640
    assert output["representation"].shape == (1, 6, 640)
