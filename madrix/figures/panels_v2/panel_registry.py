"""Canonical registry of 29 main-figure standalone panels."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

STEMS = [
    "sec0_architecture",
    "sec1_sciplex_chemistry",
    "sec2_tahoe_genotype",
    "sec3a_maynard_cohort",
    "sec3b_maynard_lopo",
    "sec3c_maynard_driver",
]


@dataclass(frozen=True)
class PanelSpec:
    stem: str
    letter: str
    slug: str
    title: str
    act: str
    width: str
    height_mm: float
    what: str
    why: str
    meaning: str
    provenance: str
    metrics: list[str] = field(default_factory=list)
    key_numbers: list[str] = field(default_factory=list)

    @property
    def filename(self) -> str:
        return f"{self.letter.upper()}_{self.slug}"

    @property
    def module_path(self) -> str:
        return f"figures/panels_v2/{self.stem.split('_')[0]}/panel_{self.letter.lower()}_{self.slug}.py"


PANELS: list[PanelSpec] = [
    PanelSpec("sec0_architecture", "A", "data_swimlane", "Three-act data swimlane", "Overview", "full", 52,
        "Horizontal swimlane of sci-Plex, Tahoe-15, and Maynard datasets with quantitative badges.",
        "Progressive evidence chain layout (not a flat dataset list).",
        "Positions chemistry → genotype → patient validation as sequential acts.",
        "figures/panels_v2/sec0/panel_a_data_swimlane.py"),
    PanelSpec("sec0_architecture", "B", "model_modules", "Modular CPA schematic", "Overview", "full", 58,
        "Tensor-flow schematic: basal encoder → latent z → MoLFormer + dose → MutationEmbedding → NB decoder → ΔX.",
        "CPA MSB-style modular architecture showing what is conditioned and predicted.",
        "Mutation-aware chemCPA extends CPA with structure and genotype modules.",
        "figures/panels_v2/sec0/panel_b_model_modules.py"),
    PanelSpec("sec0_architecture", "C", "eval_flowchart", "Evaluation decision tree", "Overview", "one_col", 95,
        "Decision tree from unseen drug → per-line OOD → few-shot genotype → patient LOPO.",
        "Makes evaluation scope and figure mapping explicit; transfer stays supplementary.",
        "Each leaf links to a main figure stem; boundaries are design choices.",
        "figures/panels_v2/sec0/panel_c_eval_flowchart.py"),
    PanelSpec("sec1_sciplex_chemistry", "A", "split_violin", "OOD split distribution", "Chemistry (sci-Plex A549)", "one_col", 78,
        "Violin + box of per-condition R² logFC (top-20 DEG) across train, valid, and OOD splits.",
        "PerturbNet/chemCPA benchmarking: distributions communicate OOD difficulty better than one median bar.",
        "Unseen drugs with strong signatures remain predictable from MoLFormer on fixed A549 background.",
        "figures/panels_v2/sec1/panel_a_split_violin.py", metrics=["sci_plex_ood_logfc_median"], key_numbers=["OOD median R² logFC = **0.5599**"]),
    PanelSpec("sec1_sciplex_chemistry", "B", "moa_rank", "MoA-ranked drug accuracy", "Chemistry (sci-Plex A549)", "full", 95,
        "Ranked dot plot of drug-level R² mean at 10 µM, colored by MoA; OOD drugs ringed.",
        "Connects prediction accuracy to mechanism classes (chemCPA embedding logic).",
        "Accuracy is not uniform — epigenetic and kinase classes show distinct profiles.",
        "figures/panels_v2/sec1/panel_b_moa_rank.py"),
    PanelSpec("sec1_sciplex_chemistry", "C", "hdac_dumbbell", "HDAC train vs OOD dumbbell", "Chemistry (sci-Plex A549)", "one_col", 72,
        "Dumbbell plot: train vs OOD R² logFC for Pracinostat, Dacinostat, Givinostat at 10 µM.",
        "Highlights generalization within an MoA family, not just aggregate OOD median.",
        "OOD HDAC exemplars retain high logFC R² despite never being seen during training.",
        "figures/panels_v2/sec1/panel_c_hdac_dumbbell.py",
        metrics=["pracinostat_10uM_ood_logfc_r2", "dacinostat_10uM_ood_logfc_r2", "givinostat_10uM_ood_logfc_r2"],
        key_numbers=["Pracinostat **0.9630**", "Dacinostat **0.9333**", "Givinostat **0.8617**"]),
    PanelSpec("sec1_sciplex_chemistry", "D", "bubble_screen", "OOD effect bubble screen", "Chemistry (sci-Plex A549)", "one_col", 78,
        "Bubble chart: true vs predicted mean |logFC| per OOD drug; bubble size = R².",
        "chemCPA counterfactual screen — ordering preservation for in-silico prioritization.",
        "Pearson r ≈ 0.97 means relative drug potency ranking is preserved on held-out compounds.",
        "figures/panels_v2/sec1/panel_d_bubble_screen.py", metrics=["ood_effect_magnitude_pearson_r"], key_numbers=["Pearson r = **0.9668**"]),
    PanelSpec("sec1_sciplex_chemistry", "E", "mean_expression_split", "Mean-expression split benchmark", "Chemistry (sci-Plex A549)", "one_col", 78,
        "Boxplot of R² mean post-treatment expression (top-20 DEG) across train, valid, and OOD splits.",
        "Separates absolute profile reconstruction from directional Δlog1p performance.",
        "OOD median R² mean ≈ 0.978 despite negative Δlog1p medians on weak-effect train/valid conditions.",
        "figures/panels_v2/sec1/panel_e_mean_expression_split.py", key_numbers=["OOD median R² mean ≈ **0.978**"]),
    PanelSpec("sec1_sciplex_chemistry", "F", "molformer_vs_morgan", "MoLFormer vs Morgan ablation", "Chemistry (sci-Plex A549)", "one_col", 72,
        "Bar chart of OOD median R² logFC for MoLFormer (150 ep) vs Morgan fingerprints (25 ep).",
        "Tests whether transformer structure embeddings outperform circular fingerprints on unseen drugs.",
        "MoLFormer modestly exceeds Morgan on OOD median; epoch counts were not matched.",
        "figures/panels_v2/sec1/panel_f_molformer_vs_morgan.py",
        metrics=["sci_plex_ood_logfc_median", "sci_plex_morgan_ood_logfc_median"],
        key_numbers=["MoLFormer **0.560**", "Morgan **0.536**"]),

    PanelSpec("sec2_tahoe_genotype", "A", "dot_strip", "Per-line OOD dot-strip", "Genotype (Tahoe-15)", "one_col", 110,
        "Dot-strip per line with median diamond; point size = evaluable drugs; A549 ringed.",
        "Line-specific chemical axis without leaderboard bar chart distortion.",
        "10/14 lines show positive median logFC R² when target line is observed.",
        "figures/panels_v2/sec2/panel_a_dot_strip.py", metrics=["perline_positive_lines", "a549_perline_median"], key_numbers=["**10/14** positive", "A549 ≈ **0.674**"]),
    PanelSpec("sec2_tahoe_genotype", "B", "slopegraph", "Few-shot slopegraph", "Genotype (Tahoe-15)", "one_col", 110,
        "Slopegraph free → mutation median R² logFC per target line, sorted by Δ.",
        "PerturbNet-style paired comparison emphasizing direction of change.",
        "MutationEmbedding improves prediction on the target line background more often than not.",
        "figures/panels_v2/sec2/panel_b_slopegraph.py"),
    PanelSpec("sec2_tahoe_genotype", "C", "raincloud", "Condition-level raincloud", "Genotype (Tahoe-15)", "full", 95,
        "Raincloud of ΔR² logFC (mutation − free) per target line.",
        "Shows where genotype conditioning wins/loses at condition granularity.",
        "Median ΔR² logFC = +0.1498 across 1,460 paired comparisons.",
        "figures/panels_v2/sec2/panel_c_raincloud.py", metrics=["tahoe_median_delta_r2_logfc"], key_numbers=["median Δ = **+0.1498**"]),
    PanelSpec("sec2_tahoe_genotype", "D", "tertile_win", "Win fraction by effect tertile", "Genotype (Tahoe-15)", "one_col", 72,
        "Grouped proportion bars: mutation win fraction by true effect-size tertile with n labels.",
        "Stratification shows gains concentrate on strong-effect conditions.",
        "Overall mutation win rate = 58.2% of paired target-drug conditions.",
        "figures/panels_v2/sec2/panel_d_tertile_win.py", metrics=["tahoe_mutation_win_percent"], key_numbers=["win rate = **58.2%**"]),
    PanelSpec("sec2_tahoe_genotype", "E", "perline_summary", "Per-line OOD summary bars", "Genotype (Tahoe-15)", "one_col", 110,
        "Horizontal bar chart of per-line median R² logFC on held-out drugs, colored by sign.",
        "Compact view of the per-line held-out-drug regime complementing the dot-strip panel.",
        "10/14 lines positive; A549 highest at ≈ 0.674.",
        "figures/panels_v2/sec2/panel_e_perline_summary.py", metrics=["perline_positive_lines", "a549_perline_median"],
        key_numbers=["**10/14** positive", "A549 ≈ **0.674**"]),
    PanelSpec("sec2_tahoe_genotype", "F", "crossline_transfer", "Cross-line transfer heatmap", "Genotype (Tahoe-15)", "one_col", 95,
        "Heatmap of transfer R² logFC (source × target) with diagonal masked.",
        "Documents failure of zero-shot cross-line transfer without target-line DMSO support.",
        "Off-diagonal median ≈ −5.42 — supplementary limitation, not a main-figure claim.",
        "figures/panels_v2/sec2/panel_f_crossline_transfer.py", metrics=["transfer_offdiag_logfc_median"],
        key_numbers=["off-diagonal median ≈ **−5.42**"]),

    PanelSpec("sec3a_maynard_cohort", "A", "compartment_umap", "Compartment-split UMAP", "Tissue cohort (Maynard)", "full", 72,
        "Faceted UMAP: malignant vs non-malignant cells on shared embedding.", "Standard atlas view establishing tumor microenvironment context before LOPO.",
        "Malignant compartment is the prediction anchor for tissue application.", "figures/panels_v2/sec3a/panel_a_compartment_umap.py"),
    PanelSpec("sec3a_maynard_cohort", "B", "patient_umap", "Malignant patient UMAP", "Tissue cohort (Maynard)", "one_col", 78,
        "Malignant-only UMAP colored by patient with centroid labels and n cells.", "Patient-colored malignant landscape anchors inter-patient heterogeneity for LOPO.",
        "Seven evaluable tumors provide untreated malignant controls for prediction.", "figures/panels_v2/sec3a/panel_b_patient_umap.py"),
    PanelSpec("sec3a_maynard_cohort", "C", "state_umap", "Malignant state UMAP", "Tissue cohort (Maynard)", "one_col", 78,
        "Malignant UMAP colored by transcriptional state with light convex hulls.", "States used in downstream LOPO and driver validation.",
        "MP clusters define malignant transcriptional programs tested in Act 3.", "figures/panels_v2/sec3a/panel_c_state_umap.py"),
    PanelSpec("sec3a_maynard_cohort", "D", "marker_dotplot", "Canonical marker dotplot", "Tissue cohort (Maynard)", "full", 85,
        "Scanpy-style dotplot: percent expressed + mean z-score for canonical markers.", "Biological identity QC before model application.",
        "Cell-type annotation is concordant with canonical lung tumor markers.", "figures/panels_v2/sec3a/panel_d_marker_dotplot.py"),
    PanelSpec("sec3a_maynard_cohort", "E", "program_ridges", "Program score ridges", "Tissue cohort (Maynard)", "full", 85,
        "Ridge plot of EMT, Alveolar, IFN/MHC, Cell-cycle scores by malignant state.", "Programs tested in LOPO validation (especially EMT, r = 0.8247).",
        "State-stratified program structure motivates program-level validation claims.", "figures/panels_v2/sec3a/panel_e_program_ridges.py"),
    PanelSpec("sec3a_maynard_cohort", "F", "patient_tx_stack", "Per-patient TN/TX stack", "Tissue cohort (Maynard)", "one_col", 72,
        "Stacked bar per patient: TN / TX / unknown among malignant cells.", "Treatment context is patient-specific, not a single global fraction.",
        "Treatment-naïve malignant cells anchor counterfactual drug predictions.", "figures/panels_v2/sec3a/panel_f_patient_tx_stack.py"),
    PanelSpec("sec3b_maynard_lopo", "A", "forest_lopo", "LOPO forest plot", "Tissue LOPO", "one_col", 78,
        "Forest plot: per-patient Pearson ΔX with reference at pooled-training median.", "PERCEPTION-style patient holdout validation.",
        "LOPO pooled median 0.3732 beats in-sample pooled reference 0.1597.", "figures/panels_v2/sec3b/panel_a_forest_lopo.py",
        metrics=["lopo_pooled_pearson_deltaX", "pooled_training_pearson_deltaX"], key_numbers=["LOPO **0.3732**", "pooled ref **0.1597**"]),
    PanelSpec("sec3b_maynard_lopo", "B", "emt_joint", "EMT joint scatter", "Tissue LOPO", "one_col", 78,
        "Regression scatter with 95% band and marginal histograms for EMT program (driver-matched).", "Strongest program-level validation signal in LOPO.",
        "EMT pred–obs Pearson r = 0.8247 under patient holdout.", "figures/panels_v2/sec3b/panel_b_emt_joint.py",
        metrics=["emt_program_pred_obs_r_driver_matched"], key_numbers=["Pearson r = **0.8247**"]),
    PanelSpec("sec3b_maynard_lopo", "C", "state_heatmap", "State-stratified heatmap", "Tissue LOPO", "full", 95,
        "Annotated heatmap: patient × state Pearson ΔX with driver side colors.", "State-stratified concordance for EGFR/ALK patients.",
        "TH248 Respiration reaches best Pearson 0.5342.", "figures/panels_v2/sec3b/panel_c_state_heatmap.py",
        metrics=["th248_respiration_best_pearson"], key_numbers=["TH248 Respiration **0.5342**"]),
    PanelSpec("sec3b_maynard_lopo", "D", "th226_lollipop", "TH226 gene lollipop", "Tissue LOPO", "one_col", 95,
        "Diverging lollipop of shared top-20 genes for TH226 osimertinib strict case.", "Single-patient strict validation case study.",
        "TH226 osimertinib Pearson ΔX = 0.4155 with concordant downregulated genes.", "figures/panels_v2/sec3b/panel_d_th226_lollipop.py",
        metrics=["lopo_strict_th226_osimertinib_pearson"], key_numbers=["Pearson ΔX = **0.4155**"]),
    PanelSpec("sec3c_maynard_driver", "A", "tile_support", "Driver × state support tiles", "Driver biology", "full", 85,
        "Tile plot: driver × state with TN cell count and TN fraction annotated.", "Shows where predictions have adequate malignant support.",
        "Driver-matched predictions require sufficient TN cells per state.", "figures/panels_v2/sec3c/panel_a_tile_support.py"),
    PanelSpec("sec3c_maynard_driver", "B", "driver_match_dots", "Driver-match paired dots", "Driver biology", "one_col", 78,
        "Paired dot plot: driver-matched vs off-target kinase response scores per driver.", "Mechanism alignment improves predicted response ranking.",
        "Matched drugs score higher than off-target kinases within each driver class.", "figures/panels_v2/sec3c/panel_b_driver_match_dots.py"),
    PanelSpec("sec3c_maynard_driver", "C", "program_cluster", "Clustered program heatmap", "Driver biology", "full", 95,
        "Clustered heatmap of predicted program shifts × drug class with driver row.", "Biology beyond scalar metrics — pathway-level predicted shifts.",
        "Driver-matched drugs induce coherent program signatures.", "figures/panels_v2/sec3c/panel_c_program_cluster.py"),
    PanelSpec("sec3c_maynard_driver", "D", "strict_pooled", "Strict vs pooled alignment", "Driver biology", "one_col", 78,
        "Side-by-side pred–obs scatter for strict vs pooled validation scopes.", "Separates exploratory pooling from strict patient/drug validation.",
        "Pooled training Pearson ΔX reference = 0.1597.", "figures/panels_v2/sec3c/panel_d_strict_pooled.py",
        metrics=["pooled_training_pearson_deltaX"], key_numbers=["pooled ref = **0.1597**"]),
]

PANEL_BY_KEY: dict[tuple[str, str], PanelSpec] = {(p.stem, p.letter.upper()): p for p in PANELS}
PANELS_BY_STEM: dict[str, list[PanelSpec]] = {}
for p in PANELS:
    PANELS_BY_STEM.setdefault(p.stem, []).append(p)

BUILDERS: dict[tuple[str, str], Callable] = {}
