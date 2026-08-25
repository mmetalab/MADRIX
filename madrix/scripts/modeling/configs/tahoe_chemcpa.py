"""Tahoe-15 chemCPA hyperparameters with stronger disentanglement tuning.

Seeded from `sciplex3_chemcpa.py`, with higher adversarial pressure to improve
weak-effect logFC recovery on cross-line transfer benchmarks.
"""

from madrix.scripts.modeling.configs.sciplex3_chemcpa import (
    ae_hparams as _base_ae,
    trainer_params as _base_trainer,
)

ae_hparams = {**_base_ae}

trainer_params = {
    **_base_trainer,
    "reg_adv": 30.0,
    "pen_adv": 0.2,
    "n_epochs_adv_warmup": 120,
    "n_epochs_mixup_warmup": 15,
    "mixup_alpha": 0.15,
    "adv_steps": 2,
}

train_kwargs = {
    "max_epochs": 120,  # match n_epochs_adv_warmup so adversary finishes warmup
    "use_gpu": False,
    "batch_size": 512,
    "early_stopping_patience": 10,
    "check_val_every_n_epoch": 5,
}
