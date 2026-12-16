# Sourced by the frozen encoder jobs after workspace and repo are set.
environment=coral-rna-fm
epoch=4
encoder_args=(--rna-backbone rna-fm)
case "${1:?Expected dnabert2, rna_fm or rinalmo_mega}" in
  dnabert2)
    environment=coral
    epoch=3
    run=frozen_dnabert2_coral
    encoder_args=(--rna-backbone dnabert2 --rna-encoder "$repo/DNABERT-2-117M") ;;
  rna_fm)
    run=rna_fm_coral ;;
  rinalmo_mega)
    run=frozen_rinalmo_mega_coral
    encoder_args=(--rna-backbone rinalmo-mega) ;;
  *) echo "Unknown encoder: $1" >&2; exit 2 ;;
esac
python="$workspace/.conda/envs/$environment/bin/python"
scores="$state_root/results/${run}_eclip_l1001_test"
probability="${1}_coral_probability"
export HF_HOME="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"
