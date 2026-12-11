"""CORAL model loading: our subclasses hold exactly the original model.

The tests marked ``coral`` need the CORAL environment and the real weights; they are deselected
by default (run them with ``pytest -m coral``).
"""

import pytest

from src.config import load_config

SEED = 0
PAIRS = 2


def test_coral_config_composes() -> None:
    cfg = load_config("coral")
    root = cfg.paths.root
    assert cfg.model.repo == f"{root}/Models/Coral"
    assert cfg.model.checkpoint == f"{root}/Models/Coral/checkpoints/coral-epoch-9"
    assert cfg.model.rna_encoder == f"{root}/Models/Coral/DNABERT-2-117M"
    assert cfg.model.protein_encoder == "facebook/esm2_t30_150M_UR50D"


@pytest.fixture(scope="module")
def models():
    """The original CORAL model and ours, built from the same checkpoint and the same seed."""
    torch = pytest.importorskip("torch")
    peft = pytest.importorskip("peft")
    from src.coral_pipeline.loading import add_coral_repo, load_model

    model_cfg = load_config("coral").model
    add_coral_repo(model_cfg.repo)
    from coral.model import CoralConfig, CoralPretraining

    # The seed fixes the few weights that are neither pretrained nor in the checkpoint.
    torch.manual_seed(SEED)
    config = CoralConfig(
        rna_encoder_checkpoint=model_cfg.rna_encoder,
        protein_encoder_checkpoint=model_cfg.protein_encoder,
    )
    original = peft.PeftModel.from_pretrained(CoralPretraining(config=config), model_cfg.checkpoint)
    original = original.merge_and_unload().eval()

    torch.manual_seed(SEED)
    ours = load_model(
        model_cfg.repo, model_cfg.checkpoint, model_cfg.rna_encoder, model_cfg.protein_encoder
    )
    return model_cfg, original, ours


@pytest.mark.coral
def test_our_classes_wrap_the_original_ones(models) -> None:
    from coral import model as original_module

    from src.coral_pipeline import model as our_module

    _, original, ours = models
    assert type(original) is original_module.CoralPretraining
    assert type(original.bert) is original_module.Coral
    assert type(ours) is our_module.CoralPretraining
    assert type(ours.bert) is our_module.Coral
    assert isinstance(ours, original_module.CoralPretraining)
    assert isinstance(ours.bert, original_module.Coral)


@pytest.mark.coral
def test_same_weights_as_the_original(models) -> None:
    import torch

    _, original, ours = models
    expected = original.state_dict()
    found = ours.state_dict()
    assert list(found) == list(expected)
    different = [name for name in expected if not torch.equal(expected[name], found[name])]
    assert different == []


@pytest.mark.coral
def test_adapters_are_merged_and_model_is_in_eval_mode(models) -> None:
    _, _, ours = models
    assert not ours.training
    assert not any(module.training for module in ours.modules())
    assert [name for name in ours.state_dict() if "lora" in name.lower()] == []
    assert [name for name, _ in ours.named_modules() if "base_layer" in name] == []


@pytest.mark.coral
def test_stages_are_where_the_design_expects_them(models) -> None:
    _, _, ours = models
    bert = ours.bert
    assert type(bert.rna_encoder).__name__ == "BertModel"
    assert type(bert.protein_encoder).__name__ == "EsmModel"
    assert (bert.projection.in_features, bert.projection.out_features) == (640, 768)
    assert len(bert.cross_encoder.cross_layers) == 2
    assert (bert.pooler.dense.in_features, bert.pooler.dense.out_features) == (1536, 768)
    head = ours.cls.seq_relationship
    assert (head.in_features, head.out_features) == (768, 2)


@pytest.mark.coral
def test_same_predictions_as_the_original(models) -> None:
    import pandas as pd
    import torch
    from transformers import AutoTokenizer

    model_cfg, original, ours = models
    pairs = pd.read_csv(f"{model_cfg.repo}/examples/sample_pairs.csv").head(PAIRS)
    rna_tokenizer = AutoTokenizer.from_pretrained(model_cfg.rna_encoder, trust_remote_code=True)
    protein_tokenizer = AutoTokenizer.from_pretrained(model_cfg.protein_encoder)
    rna = rna_tokenizer(list(pairs["RNA_seqs"]), padding=True, return_tensors="pt")
    protein = protein_tokenizer(list(pairs["Prot_seqs"]), padding=True, return_tensors="pt")
    rna_batch = {"input_ids": rna["input_ids"], "attention_mask": rna["attention_mask"]}
    protein_batch = {
        "input_ids": protein["input_ids"],
        "attention_mask": protein["attention_mask"],
    }

    with torch.no_grad():
        expected = original(rna_batch, protein_batch, return_logit_margin=True)
        found = ours(rna_batch, protein_batch, return_logit_margin=True)

    assert len(found) == len(expected) == 3
    for expected_tensor, found_tensor in zip(expected, found, strict=True):
        assert torch.equal(expected_tensor, found_tensor)


@pytest.mark.coral
def test_protein_encoder_is_the_lora_finetuned_one(models) -> None:
    """Our protein encoder is CORAL's fine-tuned ESM-2, not the plain pretrained one."""
    import torch
    from transformers import AutoTokenizer, EsmModel

    model_cfg, _, ours = models
    encoder = ours.bert.protein_encoder
    plain = EsmModel.from_pretrained(model_cfg.protein_encoder).eval()

    # The merged LoRA weights differ from plain ESM-2 in the attention and dense layers.
    plain_weights = plain.state_dict()
    changed = [
        name
        for name, weight in encoder.state_dict().items()
        if name in plain_weights
        and not name.startswith("pooler.")
        and not torch.equal(weight, plain_weights[name])
    ]
    assert any("attention.self.query.weight" in name for name in changed)
    assert len(changed) > 100

    # On a real protein it reproduces the saved states of the fine-tuned encoder.
    paths = load_config("coral").paths
    cached = torch.load(paths.coral_protein_states, map_location="cpu", weights_only=True)
    cached = cached["embeddings"]["QKI"]
    input_ids = cached["input_ids"].unsqueeze(0)
    attention_mask = cached["attention_mask"].unsqueeze(0)
    with torch.no_grad():
        found = encoder(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state[0]
        untuned = plain(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state[0]
    assert tuple(found.shape) == tuple(cached["last_hidden_state"].shape)
    assert (found - cached["last_hidden_state"]).abs().max().item() < 1e-4
    assert (untuned - cached["last_hidden_state"]).abs().max().item() > 1.0
