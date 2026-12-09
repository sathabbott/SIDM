# Matched 2024 signal cutflows and shapes

For scaled signal yields, apply the [four-trigger luminosity patch](../normalization/trigger_luminosity.patch)
in the disposable analysis checkout before running the campaign or reading its
merged output. The [study setup](../README.md) includes the value check.

Compare the two formats on the same generated events. The registered simulation
contains 52 pairs with 22,400 input events per format. Both use the default
tuned Winter22 electron ID. The worker resolves the format from the sample
catalog and uses native MiniAOD-made displaced standalone muon segment counts
and the estimated EXONanoAOD totals.

## Run the paired campaigns

Use [the standard Condor campaign workflow](../../../../condor/README.md#23-campaigns-from-one-yaml-config-campaignpy).
Run from the repository root with the SIDM environment active. Use
[reference.yaml](reference.yaml) and [rebuilt.yaml](rebuilt.yaml) as the config
paths. These configs run both reconstructed channels with `abcd_limits`,
pileup nominal/up/down, and the uncorrected weight. For the original two-pair
pilot use copies of the configs with unique names and output directories,
`max_files: 1`, and a sample list containing Ob and Od (lines 2 and 4 of
[samples.txt](samples.txt)). The default in the shared submitter is
`trace_mode: none`. The paired configs choose `cutflow`, which includes
the selected-event and cross-check branches enabled by `pileup`.

Finish the campaign's status and skipped-file checks before merging. Place its
merged `<sample>.coffea` files in `$merged/reference` and `$merged/rebuilt`.
Each merged file should contain exactly one sample.

```bash
study=sidm/studies/run3_task3/paired
python "$study/registered_coverage.py" "$work/coverage.csv" # add --pilot for Ob_s000 and Od_s000
python "$study/collect.py" "$work/coverage.csv" "$merged" "$work/paired"
python "$study/collect_cutflow.py" "$work/coverage.csv" "$merged" "$work/paired"
python "$study/export_raw.py" "$work/coverage.csv" "$work/paired" "$work/raw"
```

The coverage CSV has `point,sample,chunk,events,EXONanoAOD,MiniAOD_made`.
When `point` already holds the exact catalog sample name, `sample` can be
omitted. Regenerated cohorts supply their own coverage CSV. Event keys include
the generated chunk plus run, lumisection and event. The baseline uses `s`
and `h` chunk names. Retained samples can use `L`.

The collector checks each ABCD mass-bin sum and sum of squares against the
event trace. It writes `cutflows.csv`, `regions.csv`, `mass-shapes.csv`,
`paired-differences.csv`, `coverage.csv` and `selected-ids.csv`. The separate
per-cut reduction verifies the generated event keys and cumulative survival
masks. It writes `cutflow-precision.csv` and the event migrations. All sums
have the ordinary worker's luminosity, cross-section and filter normalization
divided out. The per-format counting error is √Σw². The paired counting error
is √Σ(w_Mini − w_EXO)², using zero for an event that fails a cut or region in
one format. The two periods of evidence use the same pinned selection and
pileup payload.

For an independent no-correction pilot comparison, produce raw shards with
`python "$study/raw_worker.py" "$work/raw-shards"`, then run:

```bash
python "$study/collect_raw.py" sidm/configs/ntuples/signal_run3_matched_2024.yaml \
  "$work/raw-shards" "$work/raw-pilot" --pilot
python "$study/collect.py" "$work/coverage.csv" "$merged" "$work/paired" \
  --raw-benchmark "$work/raw-pilot" --check-raw-cutflows
```

`collect_raw.py` also accepts saved full no-correction shards. The regular
full-campaign `export_raw.py` instead exports the uncorrected categories of
the pileup run into the same downstream CSV schema. Supply
`normalization/efficiencies.csv` from the normalization workflow to
`plot_shapes.py <paired-output-dir> <efficiencies.csv>`.

## Results and targeted replay

The original matched cohort went from 659 to 650 nominal-region-A events in
4μ. The pileup-weighted change was −10.389 ± 3.837 before luminosity scaling.
The same 70 events entered nominal region A in 2μ2e in both formats.

To replay the 4μ mass migration for Od_s000 event 378, run
`python "$study/replay_mass.py" "$work/coverage.csv"`. It changes only the
cross-cleaning decision for the fourth indexed displaced standalone muon in
the MiniAOD-made event. The reference and rebuilt lepton-jet mass values are
1,630.5 and 812.7 GeV. Restoring the track recovers the reference pair in this
one simulated event.

See [the independent old-v2 comparison](old_v2/README.md) for the counts,
efficiencies and shapes of the same eight generated hypotheses in independent
simulation.
