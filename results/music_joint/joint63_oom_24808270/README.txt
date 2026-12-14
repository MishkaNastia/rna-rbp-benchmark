Job 24808270, 2026-12-10 14:13 -> 14:56, gnode39, RTX 4090, cache read from GPFS.
State: OUT_OF_MEMORY (host RAM, 90 GB ceiling), killed during epoch 2.

Kept for the record, not for resuming: the corrected run changes --buffer-blocks from 64
to 8, which is part of the resume fingerprint, so these checkpoints are deliberately not
reusable. Epoch 1 result: train loss 0.6380 auc 0.6897 | val loss 0.7031 auc 0.6134, 1523 s.

Cause: two loaders, each with its own pool of persistent workers. Training buffers took
16 x 64 blocks x 64 windows x 515 KB = 33.8 GB, and 32 resident worker processes (16 train
+ 16 val) about 42 GB more. The benchmark had built only the training loader, so it never
saw the validation pool and reported a configuration that was not the one that would run.
