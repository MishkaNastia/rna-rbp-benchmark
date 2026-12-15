"""CORAL model loading: our subclasses hold exactly the original model.

The tests marked ``coral`` need the CORAL environment and the real weights; they are deselected
by default (run them with ``pytest -m coral``).
"""

import pytest

from src.config import load_config

SEED = 0
PAIRS = 2
SHORT_RNA, SHORT_PROTEIN = 30, 40  # lengths of the shortened pair that forces padding


def test_coral_config_composes() -> None:
    cfg = load_config("coral")
    root = cfg.paths.root
    assert cfg.model.repo == f"{root}/Models/Coral"
    assert cfg.model.checkpoint == f"{root}/Models/Coral/checkpoints/coral-epoch-9"
    assert cfg.model.rna_encoder == f"{root}/Models/Coral/DNABERT-2-117M"
    assert cfg.model.protein_encoder == "facebook/esm2_t30_150M_UR50D"
    assert (
        cfg.paths.coral_runs_dir == f"{root}/predictions/coral/eclip_l201_test_attention_profiles"
    )
    assert (
        cfg.paths.coral_runs_dir != cfg.paths.coral_attention_dir
    )  # never the collaborator's results
    assert cfg.predict.max_rna_tokens == 512
    assert (cfg.predict.batch_size, cfg.predict.rows_per_shard, cfg.predict.seed) == (4, 512, 42)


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
    from transformers import EsmModel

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


@pytest.fixture(scope="module")
def example_batch(models):
    """RNA-protein pairs of different lengths, tokenized and padded as CORAL does."""
    import pandas as pd
    from coral.data import CoralDataCollator
    from coral.inference import tokenize_for_inference
    from transformers import AutoTokenizer

    model_cfg, _, _ = models
    pairs = pd.read_csv(f"{model_cfg.repo}/examples/sample_pairs.csv")
    rna_tokenizer = AutoTokenizer.from_pretrained(model_cfg.rna_encoder, trust_remote_code=True)
    protein_tokenizer = AutoTokenizer.from_pretrained(model_cfg.protein_encoder)
    # CORAL's three sample pairs have similar lengths; a shortened copy of the first adds padding.
    examples = {
        "RNA_seqs": [*pairs["RNA_seqs"], pairs["RNA_seqs"][0][:SHORT_RNA]],
        "Prot_seqs": [*pairs["Prot_seqs"], pairs["Prot_seqs"][0][:SHORT_PROTEIN]],
    }
    tokenized = tokenize_for_inference(examples, rna_tokenizer, protein_tokenizer)
    features = [
        {key: values[row] for key, values in tokenized.items()} for row in range(len(pairs) + 1)
    ]
    batch = CoralDataCollator(rna_tokenizer=rna_tokenizer, protein_tokenizer=protein_tokenizer)(
        features
    )
    rna_batch = {
        "input_ids": batch["rna_input_ids"],
        "attention_mask": batch["rna_attention_mask"],
    }
    protein_batch = {
        "input_ids": batch["protein_input_ids"],
        "attention_mask": batch["protein_attention_mask"],
    }
    assert not rna_batch["attention_mask"].bool().all()  # some RNA is padded
    assert not protein_batch["attention_mask"].bool().all()  # some protein is padded
    return rna_batch, protein_batch


def flatten(outputs) -> list:
    """All tensors of a (nested) ``Coral.forward`` output, in order."""
    if isinstance(outputs, (tuple, list)):
        return [tensor for part in outputs for tensor in flatten(part)]
    return [outputs]


def assert_identical(expected, found) -> None:
    import torch

    expected, found = flatten(expected), flatten(found)
    assert len(expected) == len(found)
    for expected_tensor, found_tensor in zip(expected, found, strict=True):
        assert torch.equal(expected_tensor, found_tensor)


@pytest.mark.coral
@pytest.mark.parametrize("output_attentions", [False, True])
def test_backbone_default_path_equals_the_original_forward(
    models, example_batch, output_attentions
) -> None:
    import torch
    from coral.model import Coral as OriginalCoral

    _, _, ours = models
    rna_batch, protein_batch = example_batch
    with torch.no_grad():
        expected = OriginalCoral.forward(
            ours.bert, rna_batch, protein_batch, output_attentions=output_attentions
        )
        found = ours.bert(rna_batch, protein_batch, output_attentions=output_attentions)
    assert len(found) == (4 if output_attentions else 2)
    assert_identical(expected, found)


@pytest.mark.coral
@pytest.mark.parametrize("output_attentions", [False, True])
def test_precomputed_rna_states_replace_the_rna_encoder(
    models, example_batch, output_attentions
) -> None:
    import torch

    _, _, ours = models
    rna_batch, protein_batch = example_batch
    calls = []
    with torch.no_grad():
        expected = ours.bert(rna_batch, protein_batch, output_attentions=output_attentions)
        rna_hidden_states = ours.bert.rna_encoder(**rna_batch)[0]
        hook = ours.bert.rna_encoder.register_forward_hook(lambda *_: calls.append(1))
        try:
            found = ours.bert(
                {"attention_mask": rna_batch["attention_mask"]},
                protein_batch,
                output_attentions=output_attentions,
                rna_hidden_states=rna_hidden_states,
            )
        finally:
            hook.remove()
    assert tuple(rna_hidden_states.shape) == (*rna_batch["input_ids"].shape, 768)
    assert calls == []
    assert_identical(expected, found)


@pytest.mark.coral
def test_values_at_padded_rna_positions_do_not_matter(models, example_batch) -> None:
    import torch

    _, _, ours = models
    rna_batch, protein_batch = example_batch
    mask = rna_batch["attention_mask"].bool()
    with torch.no_grad():
        rna_hidden_states = ours.bert.rna_encoder(**rna_batch)[0]
        assert torch.all(rna_hidden_states[~mask] == 0)  # the encoder writes zeros at padding
        noisy = rna_hidden_states.clone()
        noisy[~mask] = torch.randn_like(noisy[~mask])
        only_mask = {"attention_mask": rna_batch["attention_mask"]}
        (rna_feats, protein_feats), pooled = ours.bert(
            only_mask, protein_batch, rna_hidden_states=rna_hidden_states
        )
        (noisy_rna, noisy_protein), noisy_pooled = ours.bert(
            only_mask, protein_batch, rna_hidden_states=noisy
        )
    assert torch.allclose(noisy_rna[mask], rna_feats[mask], atol=1e-5)
    assert torch.allclose(noisy_protein, protein_feats, atol=1e-5)
    assert torch.allclose(noisy_pooled, pooled, atol=1e-5)


@pytest.mark.coral
@pytest.mark.parametrize(
    ("shape", "message"),
    [
        ((2, 7), "must be"),
        ((2, 5, 768), "does not match the attention mask"),
        ((2, 7, 640), "hidden size 640, expected 768"),
    ],
)
def test_wrong_rna_states_are_refused(models, shape, message) -> None:
    import torch

    _, _, ours = models
    rna_batch = {"attention_mask": torch.ones(2, 7, dtype=torch.long)}
    with pytest.raises(ValueError, match=message):
        ours.bert(rna_batch, {}, rna_hidden_states=torch.zeros(shape))


@pytest.mark.coral
def test_full_model_default_path_equals_the_original_forward(models, example_batch) -> None:
    import torch
    from coral.model import CoralPretraining as OriginalCoralPretraining

    _, _, ours = models
    rna_batch, protein_batch = example_batch
    options = {"output_attentions": True, "return_logit_margin": True}
    with torch.no_grad():
        expected = OriginalCoralPretraining.forward(ours, rna_batch, protein_batch, **options)
        found = ours(rna_batch, protein_batch, **options)
    assert len(found) == 5  # predictions, probabilities, logit margin, cross and self attention
    assert_identical(expected, found)


@pytest.mark.coral
@pytest.mark.parametrize("with_rna_states", [False, True])
def test_precomputed_protein_states_replace_the_protein_encoder(
    models, example_batch, with_rna_states
) -> None:
    import torch

    _, _, ours = models
    rna_batch, protein_batch = example_batch
    calls = []
    with torch.no_grad():
        expected = ours(rna_batch, protein_batch, output_attentions=True)
        protein_hidden_states = ours.bert.protein_encoder(**protein_batch).last_hidden_state
        precomputed = {"protein_hidden_states": protein_hidden_states}
        if with_rna_states:
            precomputed["rna_hidden_states"] = ours.bert.rna_encoder(**rna_batch)[0]
            rna_batch = {"attention_mask": rna_batch["attention_mask"]}
            hooked = [ours.bert.protein_encoder, ours.bert.rna_encoder]
        else:
            hooked = [ours.bert.protein_encoder]
        hooks = [module.register_forward_hook(lambda *_: calls.append(1)) for module in hooked]
        try:
            # The call of the collaborator's script: the protein batch holds only the mask.
            found = ours(
                rna_batch,
                {"attention_mask": protein_batch["attention_mask"]},
                output_attentions=True,
                **precomputed,
            )
        finally:
            for hook in hooks:
                hook.remove()
    assert tuple(protein_hidden_states.shape) == (*protein_batch["input_ids"].shape, 640)
    assert calls == []
    assert_identical(expected, found)


@pytest.mark.coral
def test_cached_protein_states_give_the_same_predictions(models, example_batch) -> None:
    """The saved QKI states (the collaborator's cache) against encoding QKI on the fly."""
    import torch

    _, _, ours = models
    rna_batch, _ = example_batch
    rows = rna_batch["input_ids"].shape[0]
    cache = torch.load(load_config("coral").paths.coral_protein_states, weights_only=True)
    entry = cache["embeddings"]["QKI"]
    protein_batch = {
        "input_ids": entry["input_ids"].unsqueeze(0).expand(rows, -1),
        "attention_mask": entry["attention_mask"].unsqueeze(0).expand(rows, -1),
    }
    cached_states = entry["last_hidden_state"].unsqueeze(0).expand(rows, -1, -1)
    with torch.no_grad():
        _, expected = ours(rna_batch, protein_batch)
        _, found = ours(
            rna_batch,
            {"attention_mask": protein_batch["attention_mask"]},
            protein_hidden_states=cached_states,
        )
    print(f"max |cached - on the fly| probability: {(expected - found).abs().max().item():.2e}")
    assert torch.allclose(expected, found, atol=1e-4)


@pytest.mark.coral
@pytest.mark.parametrize(
    ("shape", "message"),
    [
        ((2, 7), "must be"),
        ((2, 5, 640), "does not match the attention mask"),
        ((2, 7, 768), "hidden size 768, expected 640"),  # already projected: refused
    ],
)
def test_wrong_protein_states_are_refused(models, example_batch, shape, message) -> None:
    import torch

    _, _, ours = models
    rna_batch, _ = example_batch
    protein_batch = {"attention_mask": torch.ones(2, 7, dtype=torch.long)}
    with pytest.raises(ValueError, match=message):
        ours(rna_batch, protein_batch, protein_hidden_states=torch.zeros(shape))
