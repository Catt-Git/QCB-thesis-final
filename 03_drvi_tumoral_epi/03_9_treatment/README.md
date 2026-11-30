# 03_9_treatment — the named programs across the three timepoints

What did the treatment do to the tumor cells? Each patient was biopsied before treatment
(`BASE`), after one cycle of pembrolizumab (`PD1`) and after pembrolizumab plus radiotherapy
(`RTPD1`); patients are grouped by response (`NR`, `R1` early responders, `R2` responders only
after RT).

`treatment_programs_tum.py` tests whether a named program (a bar of `programs_named`) goes
up or down, paired within the patient. `treatment_common.py` holds the samples, the readouts and
the hypotheses. `treatment_extra_tum.py` adds four exploratory analyses chosen after the first
results (abundance, cell cycle phase, a global test, the programs-only family) and draws the
thesis-style Figures 18, 19 and S8.

```bash
export DATA_DIR=<data root>
python3 treatment_programs_tum.py
python3 treatment_programs_tum.py --min-cells 30
python3 treatment_programs_tum.py --no-gene-level   # skip the check that needs 03_6's scores
python3 frac_high_summary_tum.py                    # after it: frac_high per program and contrast
python3 treatment_extra_tum.py                      # after it: extra analyses + thesis figures
python3 treatment_extra_tum.py --figures            # thesis figures only, from the saved tables
```

## One joint DRVI run

`drvi_tum_64_nomt` corrects the patient (`batch_key='cohort'`); the timepoint was never given to
the model, so the treatment effect stays in one shared coordinate system. One run per timepoint
would give axes with no correspondence, trained on different numbers of cells. Do not retrain
with `treatment` as a covariate: it would remove the signal measured here.

## The unit is the biopsy

Testing 42,000 cells would be pseudoreplication. The sample is `cohort × treatment` (CD45+ and
CD45− libraries pooled), with at least `--min-cells` malignant cells (default 20), and every
contrast is paired within the patient.

## The test

- **Readouts.** Each named direction (e.g. `DR 18-`) is read on its own side, as the SMI:
  `max(sign·x, 0)`, so cells on the opposite side read 0 and DR k+ and DR k- are not mirror
  images of one coordinate. It is then z-scored over all malignant cells, so deltas are in sd.
  A program readout is the mean of its directions.
- **Test.** Wilcoxon signed-rank on the per-patient difference of biopsy means, for
  `PD1_vs_BASE`, `RTPD1_vs_BASE` and `RTPD1_vs_PD1`. Fewer than 6 pairs: not tested.
- **Two BH families.** The hypotheses fixed before looking at the data (`HYPOTHESES`):

  | program | contrast | expected |
  |---|---|---|
  | HALLMARK_IFNG, MP17_INTERFERON_MHC_II_1 | PD1 vs BASE | up (IFN-γ from re-activated T cells) |
  | HALLMARK_IFNA | RTPD1 vs PD1 | up (RT-induced type-I IFN) |
  | MP19_EPITHELIAL_SENESCENCE | RTPD1 vs PD1 | up (RT-induced senescence) |
  | MP1 / MP2 cell cycle | RTPD1 vs PD1 | down (RT-induced arrest) |

  Everything else is one exploratory family; a hit there is a lead.
- **Gene-level check** (a priori programs only): the same test on 03_6's raw signature score.
  A DR that moves while its genes do not is a property of the embedding.
- **Response** is described, not tested as an interaction (2–8 patients per group and
  contrast): median delta per group with its n, plus an exploratory Kruskal–Wallis.

## Inputs

| file | written by | where |
|---|---|---|
| `embed_drvi_tum_64_nomt.h5ad` | 03_3 | `$DATA_DIR/03_tum/` |
| `program_dimensions_consensus_drvi_tum_64_nomt.csv` | 03_8 `dr_naming_tum.py` | `tables/03_8_convergence/` |
| `signature_scores_{scie,gavish_tnbc}_drvi_tum_64_nomt.csv` (optional, gene-level check) | 03_6 | `$DATA_DIR/03_tum/` |
| `shiao.h5ad` (obs only), `cnv_status.csv` (`treatment_extra_tum.py`) | 01, 03_1 | `$DATA_DIR/`, `$DATA_DIR/03_tum/` |

## Outputs

`tables/03_9_treatment/`:

- `treatment_cell_counts_*`: malignant cells per patient × timepoint (Table S2)
- `treatment_pseudobulk_*`: biopsy means and the fraction above 1 sd, per readout
- `treatment_paired_tests_*`: one row per readout × contrast (family, FDR, per-response medians, gene-level columns)
- `treatment_frac_high_summary_*`: paired medians of the fraction above 1 sd (`frac_high_summary_tum.py`)
- `treatment_extra_tum.py`: `abundance_per_biopsy_*`, `abundance_paired_tests_*`, `phase_per_biopsy_*`,
  `phase_paired_tests_*`, `global_sign_flip_*`, `programs_only_family_*`

`figures/03_9_treatment/`:

- `a_priori_trajectories`: one line per patient, response medians in bold
- `program_trajectories`: the same for every named program
- `paired_delta_programs`, `paired_delta_directions`: median paired change, a priori cells
  outlined; `*` FDR < 0.05, `°` p < 0.05 before FDR (a lead)
- `frac_high_paired_programs`: the same layout for the fraction above 1 sd (descriptive)
- `treatment_extra_tum.py`: `abundance_trajectories`, `phase_trajectories`,
  `cell_cycle_phase_share_per_biopsy` (not in the thesis), `malignant_share_per_biopsy`
  (Figure 17), `a_priori_programs_per_biopsy` (Figure 18; one file per program in
  `a_priori_program_per_biopsy_<PROGRAM>`), `paired_change_named_programs` (Figure S8)

## On `drvi_tum_64_nomt`

20 patients, 49 biopsies with ≥ 20 malignant cells: 18 pairs for `PD1_vs_BASE`, 11 for
`RTPD1_vs_BASE`, 10 for `RTPD1_vs_PD1`. 22 programs and their 31 directions, 159 tests (6 a
priori, 153 exploratory).

| program | contrast | median Δ (sd) | patients | FDR | gene level p (FDR) |
|---|---|---|---|---|---|
| MP1_CELL_CYCLE_G2_M | RTPD1 vs PD1 | −0.23 | 9 of 10 down | 0.041 | 0.004 (0.023) |
| MP2_CELL_CYCLE_G1_S | RTPD1 vs PD1 | −0.20 | 10 of 10 down | 0.012 | 0.19 (0.19) |
| MP19_EPITHELIAL_SENESCENCE | RTPD1 vs PD1 | +0.39 | 7 of 10 up | 0.097 | 0.037 (0.059) |
| HALLMARK_IFNA | RTPD1 vs PD1 | +0.17 | 8 of 10 up | 0.097 | 0.049 (0.059) |
| HALLMARK_IFNG | PD1 vs BASE | +0.11 | 12 of 18 up | 0.098 | 0.043 (0.059) |
| MP17_INTERFERON_MHC_II_1 | PD1 vs BASE | +0.06 | 11 of 18 up | 0.32 | 0.043 (0.059) |

All six move the expected way; only the radiotherapy arrest of the cell cycle passes, and only
G2/M holds on the genes themselves. No exploratory test reaches FDR < 0.05 (lowest 0.090);
42 of 153 have p < 0.05, 26 of them on `RTPD1_vs_BASE`.

## The share of cells above 1 sd — `frac_high_summary_tum.py`

Descriptive companion of the paired test, on the `frac_high` column of `treatment_pseudobulk_*`
(share of a biopsy's malignant cells whose program readout is above 1 sd; same biopsies, ≥ 20
cells). Per program and contrast, over the patients with both biopsies: the median share at each
timepoint, the median paired change and how many patients go up or down. No test, no FDR. Not in
the thesis.

- `tables/03_9_treatment/treatment_frac_high_summary_*`: 22 programs × 3 contrasts = 66 rows
  (18, 11 and 10 pairs, as the tests); shares are 0-1.
- `figures/03_9_treatment/frac_high_paired_programs_*`: median paired change in percentage points,
  rows in the order of `paired_delta_programs`, a priori cells outlined; each cell also gives the
  median share earlier → later and the patients up. The median of the paired change is not the
  difference of the two medians.

A priori cells (median change, patients up): HALLMARK_IFNG PD1 vs BASE +1.1 pp (11 of 18),
MP17 PD1 vs BASE +0.3 pp (9 of 18), MP19 RTPD1 vs PD1 +14.6 pp (7 of 10), HALLMARK_IFNA
RTPD1 vs PD1 +3.6 pp (7 of 10), MP1 RTPD1 vs PD1 −6.5 pp (4 of 10 up), MP2 RTPD1 vs PD1 −6.3 pp
(3 of 10 up).

## Extra analyses — `treatment_extra_tum.py`

Exploratory, added after the first results were seen. They read the tables above
and do not modify them.

1. **Abundance** (Figure 18): share of malignant cells among the CD45− cells of each biopsy
   (inferCNV calls of 03_1), biopsies with ≥ 50 CD45− cells, no floor on malignant cells; paired
   Wilcoxon, BH over the three contrasts, separately for the 26 patients with any malignant call
   (`gate_26`) and the 20 of the subset (`subset_20`). `gate_26`: PD1 vs BASE +0.01 (FDR 0.80),
   RTPD1 vs BASE −0.18 (FDR 0.001), RTPD1 vs PD1 −0.32 (FDR < 0.001).
2. **Cell cycle phase** (Section 4.9): share of S, G2/M and S or G2/M malignant cells (phase of
   03_2) per biopsy ≥ 20 cells, BH over the nine tests. S or G2/M after RT: 8 of 10 patients down,
   FDR 0.044.
3. **Global test** (not in the thesis): 100 000 patient-wise sign flips of the six a priori changes,
   statistic = mean of the medians oriented by the expected sign: all six p = 0.003 (two-sided).
4. **Programs-only family** (not in the thesis): the 60 exploratory program tests without the
   directions, BH over the 60 (lowest FDR 0.070) and per contrast (lowest 0.032).

## Limits

- **One biopsy per timepoint**: the timepoint cannot be separated from that biopsy's library
  or sampling site.
- **Survivor bias**: in responders the late malignant cells are the survivors, so a shift can be
  selection as much as reprogramming.
- **Power**: 20 patients, 10–18 pairs per contrast, 2–8 per response group; a null result is
  weak evidence.
- **Programs named on all timepoints together**: a state that appears only after treatment
  and is too rare to earn a direction is invisible here.
