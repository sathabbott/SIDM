# 2024 signal systematic diagnostics

For scaled signal yields, apply the [four-trigger luminosity patch](../normalization/trigger_luminosity.patch)
in the disposable analysis checkout before running the campaign or reading its
merged output. The [study setup](../README.md) includes the value check.

The two campaign configs use the tuned Winter22 electron ID and ordinary format
handling. Apply the official Summer24 C–I pileup correction. Evaluate prompt
particle-flow muon ID, electron reconstruction and photon pixel-seed veto
factors one at a time without applying them to the baseline. The isolation
variation scales the selected pair's isolation values by 1.10.

## Reproduce the checks

Run the [reference](reference.yaml) and [rebuilt](rebuilt.yaml) campaigns with
the [ordinary Condor workflow](../../../../condor/README.md#23-campaigns-from-one-yaml-config-campaignpy).
After skip checks and merging, put the local merged outputs in
`$inputs/exoNanoAOD_v2` and `$inputs/miniaod_ws20`. Use the full paired raw
benchmark and pileup-only output from the [paired study](../paired/README.md).
Use `by-era.csv` from the [luminosity calculation](../normalization/README.md).

```bash
study=sidm/studies/run3_task3/systematics
python "$study/measure.py" "$work/yields.csv" "$inputs"
python "$study/pileup_profiles.py" "$raw" "$lumi/by-era.csv" "$payload_dir" "$work/profiles.csv"
python "$study/compare.py" "$work/yields.csv" "$work/shifts.csv" "$raw" \
  --pileup-reference "$paired/regions.csv" --pileup-profiles "$work/profiles.csv"
```

For `pileup_profiles.py`, use the directory of the registered Summer24
C–I pileup correction in `sidm/configs/corrections.yaml`, which also
holds the official B and B–I profiles. Each histogram weight is quoted before
luminosity scaling. Up and down changes for each prompt payload are relative
to that payload's own nominal factor.

For a smoke test, `pilot.py <output-dir>` runs the four Ob/Od pilot inputs
through the nominal worker. Pass `--pilot` to `measure.py` and
`compare.py` and use the same two-pair raw benchmark. The `jet_pilot.py`
script measures the Summer24 total jet energy scale (JES) effect on isolation
with the candidate pair and stored jet four-vectors fixed.

## Finding and interpretation

- The prompt photon pixel-seed veto diagnostic changes the direct 2μ2e
  region-A yield by −9.66% to −11.62%. Validating displaced electrons
  reconstructed as photons remains open.
- The +10% isolation diagnostic removes one region-A event in each format
  at Oe. In the Ob/Od pilot, the fixed-pair Summer24 JES shifts move zero
  region-A events. Jet recalibration and resolution remain open.
- Treat 1.6% as the preliminary 2024 luminosity calibration uncertainty.
  Cross-year correlation and trigger coverage still need confirmation.
- The official era-B pileup substitution changes the nominal yield by at
  most 0.01098% in the eight matched points. Exact trigger-lumisection
  reweighting remains open.
- Displaced standalone muon efficiency, displaced object efficiencies
  and the residual muon and electromagnetic lepton-jet uncertainties require
  Run 3 validation. The 2018 L1 prefiring variation stays outside the 2024
  diagnostic baseline.
