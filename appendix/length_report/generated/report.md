# CORAL eCLIP sequence-length comparison

Lengths: 101, 201, 401, 801, 1001 nt.
Paired RBPs: 98.

`mean_change_per_doubling` is the average within-RBP metric change when sequence length doubles; its 95% CI is bootstrapped over RBPs.

```csv
metric,n_paired_rbps,mean_change_per_doubling,mean_change_ci_low,mean_change_ci_high,macro_spearman_rho,macro_spearman_p_value
accuracy,98,0.004212,0.002676,0.005737,1.000000,0.000000
balanced_accuracy,98,0.004212,0.002676,0.005712,1.000000,0.000000
f1_macro,98,-0.008516,-0.011954,-0.004957,-0.700000,0.188120
auroc,98,0.005914,0.003009,0.008885,0.900000,0.037386
auprc,98,0.008746,0.006016,0.011654,1.000000,0.000000
```
