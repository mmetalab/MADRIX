"""Hyper-parameters for the sci-Plex 3 A549 chemCPA run (MoLFormer drug embeddings).

Seeded from the combosciplex RDKit benchmark config (cpa-tools tutorial), adapted for:
- A549-only (single line -> no categorical covariate),
- real 4-point dose ladder (logsigm doser),
- CPU training (larger batch for throughput).

Import:
    from madrix.scripts.modeling.configs.sciplex3_chemcpa import (
        ae_hparams,
        trainer_params,
        train_kwargs,
    )
"""

# Autoencoder / model architecture (passed to cpa.CPA(**ae_hparams))
ae_hparams = {
    "n_latent": 64,
    "recon_loss": "nb",            # raw counts
    "doser_type": "logsigm",       # dose-response over the 10nM-10uM ladder
    "n_hidden_encoder": 256,
    "n_layers_encoder": 3,
    "n_hidden_decoder": 512,
    "n_layers_decoder": 2,
    "use_batch_norm_encoder": True,
    "use_layer_norm_encoder": False,
    "use_batch_norm_decoder": True,
    "use_layer_norm_decoder": False,
    "dropout_rate_encoder": 0.25,
    "dropout_rate_decoder": 0.25,
    "variational": False,
    "seed": 0,
}

# Training plan (passed to model.train(plan_kwargs=trainer_params, ...))
trainer_params = {
    "n_epochs_kl_warmup": None,
    "n_epochs_pretrain_ae": 50,
    "n_epochs_adv_warmup": 100,
    "n_epochs_mixup_warmup": 10,
    "mixup_alpha": 0.1,
    "adv_steps": None,
    "n_hidden_adv": 128,
    "n_layers_adv": 3,
    "use_batch_norm_adv": False,
    "use_layer_norm_adv": False,
    "dropout_rate_adv": 0.2,
    "reg_adv": 10.0,
    "pen_adv": 0.1,
    "lr": 3e-4,
    "wd": 4e-7,
    "adv_lr": 3e-4,
    "adv_wd": 4e-7,
    "adv_loss": "cce",
    "doser_lr": 3e-4,
    "doser_wd": 4e-7,
    "do_clip_grad": False,
    "gradient_clip_value": 1.0,
    "step_size_lr": 45,
}

# model.train(...) arguments for the converged CPU run (all ~244k A549 cells)
train_kwargs = {
    "max_epochs": 150,
    "use_gpu": False,              # MPS lacks aten::lgamma.out for the NB loss
    "batch_size": 512,
    "early_stopping_patience": 10,
    "check_val_every_n_epoch": 5,
}

# Smoke-test override (Phase B): fast end-to-end validation
smoke_train_kwargs = {**train_kwargs, "max_epochs": 3, "batch_size": 256,
                      "early_stopping_patience": 5, "check_val_every_n_epoch": 1}
