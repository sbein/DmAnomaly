# Run 3 anomaly framework assessment

## Current pilot flow

The present codebase contains a usable pilot chain:

1. `submit_skim_condor.py` queries DAS, chunks file lists, and submits `skim_dataset.py`.
2. `skim_dataset.py` reads NanoAOD, computes flat kinematics, optionally performs DY proxy cleaning, and writes chunk-level ROOT files.
3. `mergechunks.py` merges chunk outputs, builds grouped samples, and adds `w_lumi1pb` to MC.
4. `train_anomaly_classifier.py` trains the pilot anomaly classifier.
5. `refineSimulationToData.py` trains DCTR in the cleaned DY proxy region.
6. `apply_dcrt_weights.py` writes DCTR scores and weights.
7. `plot_anomaly_scores.py` makes pilot closure-style plots.

The strongest reusable pieces are:

- the DY proxy-cleaning implementation in `skim_dataset.py`
- the pilot DCTR diagnostics in `refineSimulationToData.py`
- the existing sample bookkeeping in `samples.py`
- the current Condor submission skeleton

## Important findings

### Producer and consumer schemas had drifted apart

Production skims write `tEvent`, while several ML scripts still expected `Events`. The skimmer also did not write `ptmiss`, although downstream ML used it as an input feature. This meant the production path and the pilot dry-run path were no longer honest versions of the same workflow.

### Empty selected chunks were dangerous in two ways

Empty `tEvent` trees previously wrote only the `event` branch, which could poison `hadd` schema discovery. The merger then worked around that by dropping empty chunks, but doing so also dropped their raw-event counters from the MC normalization denominator. That biases `w_lumi1pb` whenever a valid raw chunk has zero selected events.

### Trigger handling was not yet production-ready

The code already discovered MET and electron trigger families, but only the electron DY branch was wired to an actual selection path. MET-family application, trigger bookkeeping, and future trigger-efficiency studies still need to be made explicit analysis objects.

### The pilot plotting layer is closure-specific

`plot_anomaly_scores.py` is useful for FastSim/FullSim closure checks, but it is not the right base for publication-quality CR validation. A dedicated data/MC CR plotter is the cleaner long-term path.

## Changes completed in the first stabilization pass

- `skim_dataset.py`
  - fixed-schema empty outputs
  - explicit `ptmiss`
  - retained `Jet*_phi`
  - cutflow CSV sidecars
  - metadata JSON sidecars
  - richer `tMeta`
  - unreadable-file and missing-branch handling
  - explicit trigger application controls

- `mergechunks.py`
  - preserves the MC raw-event denominator across empty selected chunks
  - applies empty-file protection to data as well as MC
  - reports non-empty schema mismatches before merging

- downstream tree compatibility
  - shared `get_flat_tree()` helper in `utils.py`
  - `train_anomaly_classifier.py`, `refineSimulationToData.py`, and `apply_dcrt_weights.py` now accept either `Events` or `tEvent`

- plotting
  - added `plot_control_regions.py`
  - added `configs/control_regions_template.json`

## Recommended next stages

1. Formalize analysis configuration:
   - era JSONs
   - lumi bookkeeping
   - trigger menus
   - CR/SR region definitions
   - dataset manifests

2. Turn the skimmer into a true region producer:
   - 0L baseline
   - 1L CR
   - 2L `Z->mumu` CR
   - common event-quality filters
   - trigger bookkeeping branches

3. Add merge manifests:
   - file-level provenance
   - raw and selected yields
   - schema hash
   - failed/corrupt input tracking

4. Build real CR validation:
   - 2L cleaned DY validation first
   - 1L W/ttbar validation second
   - fixed output naming
   - web-area publishing

5. Rework the ML layer around config files:
   - YAML/JSON configs
   - checkpoint metadata
   - train/val/test manifests
   - closure and calibration summaries

6. Add detector-aware monitoring:
   - run/lumisection summaries
   - trigger-path breakdowns
   - anomaly-score versus detector coordinates
   - run-by-run watch plots for iterative unblinding
