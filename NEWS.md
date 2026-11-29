# facspseudocolor 0.2.0.9000

- Fixed the EdU phase-gate overlay, which was drawn on the legacy normalized
  scale while the panels plot background-subtracted signal, so `show_phase_gates`
  put the boxes far below the data. The two bands now split at the acquisition's
  own fitted EdU boundary whenever `pseudocolor_signal` is
  `background_subtracted` and `negative_y_range` / `s_phase_y_range` are not set
  explicitly. The legacy normalized display and explicit configured ranges are
  unchanged. EdU percentages and levels were never affected: they come from the
  fitted boundary and the DNA-content regions, not from these rectangles.
- Fixed `export_flowjo_populations.py --raw-compatible-columns`, which rejected
  any FlowKit column whose PnS label contained a space (`FL2-H Propidium Iodide
  PE-H`). Cytometers that label every channel that way made the flag unusable.
  The PnN alias is now taken as the first whitespace-delimited token regardless
  of how many words follow it; duplicate aliases are still refused.
- Fixed `facs_edu_standard_v2.qmd`, which died with
  ``Error in `params$flowjo_all_events_dir <- all_events_dir` `` whenever its
  settings came from the documented `report:` configuration block. Quarto locks
  `params`, so the block's values are now resolved into a separate list. A
  `report:` block may also set only some keys; the remaining `params` defaults
  are left alone instead of being blanked.

- Bundle the complete `frozen_edu_models_v1` model collection, including the
  exact approved Single Cells and G1 frozen rules and a manifest linking them
  to the portable EdU-positive model.
- Begins a new development line for the expanded EdU workflow.
- Preserves the established EdU report at
  `facs_edu_pseudocolor_output_contract.qmd`.
- Adds the enhanced report as `facs_edu_standard_v2.qmd` instead of replacing
  the established template.
- Adds a machine-readable report catalog and a documented compatibility policy.
- Marks the interactive configurator as unfinished and experimental.

# facspseudocolor 0.1.0.9000

## Quality assurance

- Added fail-closed R-side consumption of finalized PH3 export operations and
  independent exact-identity containment validation for G1 and pH3-positive
  populations within Single Cells. Structured intermediate results are retained
  in analysis input/provenance, while verified event frames remain transient;
  production biological quantitation remains withheld, and explicit legacy
  input remains unverified while retaining its historical safety checks.

- Added the pH3 Slice 1 fail-closed local export-operation manifest, scoped
  direct-event identity fields, optional verified geometry linkage, and an
  unmistakable legacy count-only profile. Production direct identity remains
  conditional on the documented pinned FlowKit verification; sequential and
  composite fallbacks are prohibited.

- Corrected the Python-boundary test so source-checkout testing verifies the package-build exclusion rule while installed-package testing directly verifies that repository-only Python tools are absent.
- Added EdU output schema 2 with seven canonical aggregate and acquisition-level tables, explicit denominator/QC/provenance metadata, and a shared event-classification record.
- Preserved the historical five-gate, computed-positive regional median, and whole computed-positive median values through one-major-release deprecated aliases with one warning per analysis.
- Added explicit canonical EdU CSV export while keeping deprecated aliases opt-in and legacy background-divided/Figure 1 outputs outside the automatic modern set.

# facspseudocolor 0.1.0

## First lab-ready release

`facspseudocolor` is now an installable R package for validating, normalizing, quantifying, and plotting event-level signal-versus-DNA flow-cytometry data. It supports EdU incorporation, protein-of-interest measurements, and phospho-histone H3 analysis.

## Analysis modes

- Added EdU analysis with an independently fitted background model for every acquisition. EdU-negative events determine the signal baseline without requiring a separate background-control sample.
- Added protein-of-interest analysis using matched background-control samples and DNA-dependent background correction.
- Added pH3 analysis using user-defined FlowJo positivity gates, per-sample G1 DNA normalization, explicit cell-cycle boundaries, unassigned-event reporting, and G2/M boundary-sensitivity diagnostics.
- Added exact FlowJo gate-geometry extraction and gate-overlay plots for pH3 analyses.
- Added whole-population and cell-cycle-phase quantitation for background-subtracted and normalized signal representations.
- Added optional within-replicate reference normalization after background subtraction.

## Plotting and reports

- Added publication-style pseudocolor plots with consistent axes across samples and replicates.
- Made background-subtracted signal the default pseudocolor and quantitation representation.
- Added automatic and manually configurable display offsets for background-subtracted pseudocolor plots. Display offsets do not affect quantitation.
- Corrected POI cutoff-line placement when a background-subtracted display offset is used.
- Added complete, pseudocolor, quantitation, cell-cycle, diagnostic, and pH3 Quarto report templates.
- Added validated presentation overrides, partial condition-color mappings, and colorblind-friendly palette options.
- Made `cowplot` the default layout. `plotgardener` remains available as an optional dependency for fixed-size publication layouts and editable figure bundles.

## Configuration and reproducibility

- Added strict YAML configuration and input validation with explicit provenance.
- Added a Shiny-enabled Quarto configurator for assigning files, samples, conditions, biological and technical replicates, analysis roles, channels, and output settings.
- Added optional Excel-based configuration for larger experiments.
- Added structured analysis, quantitation, plotting, and safe-saving APIs.
- Added durable analysis and editable figure-bundle RDS artifacts.
- Added pure in-memory EdU, POI, and pH3 normalization APIs.
- Refused accidental overwriting of analysis results unless explicitly requested.

## Installation and portability

- Converted the workflow into an installable R package requiring R 4.2 or newer.
- Made Python optional and limited it to rebuilding population exports from FlowJo files. Python is not required to install, load, test, or use the R package with existing CSV exports.
- Made `plotgardener` optional so the standard package installation does not require Bioconductor.
- Added direct installation instructions for lab users through `pak`.
- Added automated package checks on Linux, macOS, and Windows using current and previous R releases.

## Quality assurance

- Added unit, integration, numerical-regression, artifact, plotting, and Python-boundary tests.
- Added cross-platform artifact-path tests.
- Added automated GitHub pull-request checks.
- Added contributing and security policies.
