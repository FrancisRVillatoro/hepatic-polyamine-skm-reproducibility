# Reproducibility code and data for structural kinetic analysis of hepatic polyamine metabolism

This repository is the code-and-data reproducibility package for a computational
study of hepatic methionine and polyamine metabolism. **It intentionally does not
contain the article manuscript, Online Resource 1, or journal-submission files.**

## Versions and archived releases

- **v1.0.0** is the first frozen archive (Zenodo version DOI `10.5281/zenodo.22162043`).
- **v1.0.1** consolidates the subsequent mathematical and numerical audits used in manuscript v10.2 (Zenodo version DOI `10.5281/zenodo.22274449`).
- **v1.0.2** accompanies the revised version of the article. Zenodo assigns its version DOI when the GitHub release is archived.
- Concept DOI for all versions: **10.5281/zenodo.22162042**.

No release changes a source BioModels kinetic equation. The v1.0.1 additions are compatibility-space spectral projection near the extreme high-SAM tail, reduced-cusp nondegeneracy, root-specific numerical spread for the simple-pole boundary, and direct integration of the native physiological meal schedule. The v1.0.2 additions are simple-zero verification at the two regulatory folds, an 80-digit sign audit on the extreme high-SAM compatibility-space mode, robust cusp diagnostics, a null-feedback control, explicit ensemble specifications, the canonical-data figure pipeline with provenance and hash verification, the script that draws the network schematic of the article, the arithmetic of the factorial interaction contrasts, and a runner for the final-audit scripts.

## Contents

- `code/` holds the executable Python workflows and the three source BioModels SBML files.
- `data/` holds the canonical numerical outputs, compact audit summaries, and provenance manifests.
- `requirements.txt` and `requirements-lock.txt` give the dependency specifications.
- `SHA256SUMS.txt`, `SHA256SUMS_v1.0.1.txt`, and `SHA256SUMS_v1.0.2.txt` are the checksums of the v1.0.0 baseline, of the canonical v1.0.1 audit data, and of the v1.0.2 additions and updated files.
- `V1_0_1_ADDITIONS_MANIFEST.tsv` and `V1_0_2_ADDITIONS_MANIFEST.tsv` list the files added or updated in each release.

BioModels inputs: `BIOMD0000000190`, `BIOMD0000000674`, and `BIOMD0000000450`.

## Core workflows

```bash
python code/reproduce_closures.py
python code/reproduce_substrate_inputs.py
python code/reproduce_v9_controls.py
```

## v1.0.1 audit workflows

Fast post-v1.0.0 audits:

```bash
python code/reproduce_v10_2_audits.py --skip-meal
```

Complete audit set, including the native 26-day meal-cycle convergence calculation:

```bash
python code/reproduce_v10_2_audits.py
```

Individual workflows:

```bash
python code/compatibility_spectral_projection.py
python code/cusp_nondegeneracy_check.py
python code/mu_inf_precision_audit.py
python code/native_meal_cycle_control.py
```

The native-meal calculation retains the original `floor`/`piecewise` schedule in BIOMD0000000674 and splits integration at every schedule discontinuity. The root-spread calculation uses frozen v1.0.0 asymptotic tables and reports a cross-method numerical spread, not a statistical confidence interval.

Canonical v1.0.1 audit outputs:

- `data/compatibility_spectral_projection_tail.csv`
- `data/compatibility_spectral_projection_summary.json`
- `data/cusp_nondegeneracy_check.json`
- `data/mu_inf_precision_estimates_v10_2.csv`
- `data/mu_inf_precision_summary_v10_2.json`
- `data/native_meal_cycle_day26_keypoints.csv`
- `data/native_meal_cycle_summary_v10_2.json`

`native_meal_cycle_control.py` regenerates the denser day-26 trajectory when rerun. The pre-existing v1.0.0 canonical outputs remain unchanged.

## v1.0.2 final audits and figure pipeline

| Program | Purpose | Archived outputs in `data/` |
| --- | --- | --- |
| `fold_zero_simplicity_audit.py` | simple zero eigenvalue at the two regulatory folds, by local Schur-root refinement | `fold_zero_simplicity_audit.csv`, `fold_zero_simplicity_audit.json` |
| `high_sam_tail_sign_audit.py` | sign of the rightmost compatibility-space eigenvalue on the extreme high-SAM tail, with 80 significant digits (`mpmath`) | `tail_sign_audit_summary.json`, together with the next program |
| `double_coordinate_sign_sweep.py` | double-precision stress tests of that sign over coordinate choices and complex-step increments | `double_coordinate_basis_sweep.csv`, `double_h_sweep.csv` |
| `cusp_robustness_audit.py` | reduced-cusp diagnostics across derivative steps and interpolants | `cusp_derivative_step_sweep.csv`, `cusp_unfolding_step_sweep.csv`, `cusp_interpolant_sensitivity.csv`, `released_point_residuals.csv`, `cusp_robustness_summary.json` |
| `m0_null_control_audit.py` | analytic and full-system null-feedback control at m = 0 | `m0_null_control_folds.csv`, `m0_null_control_a3p36.csv`, `m0_null_control_summary.json` |
| `ensemble_specification_audit.py` | machine-readable specification of the 2006 and directional SKM ensembles | `ensemble_sampling_specification.csv` |
| `prepare_figure_inputs.py`, `make_bmb_figures.py`, `figure_data.py` | canonical-data figure pipeline | `CANONICAL_INPUTS.json`, `DERIVED_INPUTS.json`, `FIGURE_PROVENANCE.json` |

Several of these programs read their inputs from the working folders in which they were written (`inputs/`, `outputs/`, `release_code/`, an extracted v1.0.0 release, or a figure input root that holds `CANONICAL_INPUTS.json`). They are archived unchanged, so that each one is exactly the program that produced its archived outputs. `code/run_v1_0_2_audits.py` rebuilds those folders under `build/v1.0.2_audits/` from the files of this repository, checks the SHA256 of every staged input, runs the programs there, and compares their outputs with the archived ones. It never writes to `data/`.

```bash
python code/run_v1_0_2_audits.py --dry-run            # stage every task and check its inputs
python code/run_v1_0_2_audits.py figures ensemble cusp
python code/run_v1_0_2_audits.py all                  # includes the slow 80-digit task high_sam
```

The available tasks are `figures`, `ensemble`, `cusp`, `fold_zero`, `m0`, `double`, and `high_sam`. Byte identity of the PDF figures requires the library versions of `requirements-lock.txt` and the same fonts. Numerical outputs are compared value by value.

Two compact summaries have no program of their own. `data/tail_sign_audit_summary.json` combines the multiprecision result of `high_sam_tail_sign_audit.py` with the double-precision sweeps of `double_coordinate_sign_sweep.py`, and the runner rebuilds it when both tasks have run. `data/m0_vs_reference_comparison.json` compares the folds at m = 0 in `m0_null_control_summary.json` with the folds at m = 0.680208. Its upper reference fold, 3.1086493312, is the Schur-refined value of `fold_zero_simplicity_audit.json` rounded to ten digits. Its lower reference fold, 2.723623047, differs from the refined value 2.7236230090 by 3.8e-8, which leaves the fold shifts, the widths, and their ratio unchanged at the precision quoted in the article.

## Figures of the revised article

`data/ARTICLE_FIGURE_MAP.json` relates each figure file of the revised article to the program that produces it and gives the SHA256 of the article file. The network schematic, Fig. 1, is drawn by `code/make_fig1_network.py` from the balance equations, reaction lists, and rate rules of the three SBML files. Because the schematic comes first, the generator outputs `Fig1` to `Fig9` appear in the article as Figs. 2 to 10, and Figs. S1 to S6 keep their names. Fourteen of the fifteen figures recorded in `data/FIGURE_PROVENANCE.json` are byte-identical to the corresponding article files. The exception is Fig. S3, whose legend in panel (a) was moved by hand after generation. Its data are those of the generator output. The `figures` task of the runner assembles the complete set, with the numbering of the article, in `build/v1.0.2_audits/figures/article_figures/`.

## Factorial interaction contrasts

`code/factorial_interactions.py` evaluates the two-factor interaction contrasts M x F, F x H, and M x H of the 2^3 factorial design from the eight archived equilibria in `data/factorial_vertices.csv`. It solves no model.

```bash
python code/factorial_interactions.py
```

## Validation

See `VALIDATION.md`. Static integrity:

```bash
python code/verify_release.py
```

## AI-assisted development

See `AI_ASSISTANCE.md`. Scientific outputs remain subject to human verification and responsibility.

## License and third-party inputs

Original repository code and metadata are MIT licensed. The three BioModels SBML files are distributed by BioModels under CC0 1.0; see `THIRD_PARTY_NOTICES.md`.

## Funding

This work was supported by Universidad de Málaga, project PRO-B4-2026-011 (Plan Propio de Investigación, Transferencia y Divulgación Científica).

## Citation

For v1.0.0, use Zenodo DOI `10.5281/zenodo.22162043`. For v1.0.1, use Zenodo DOI `10.5281/zenodo.22274449`. For v1.0.2, use the version DOI shown on its Zenodo record. The concept DOI `10.5281/zenodo.22162042` always resolves to the latest archived repository version.
