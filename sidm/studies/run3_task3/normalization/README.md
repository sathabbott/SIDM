# 2024 trigger exposure and matched-signal normalization

For scaled signal yields, apply the [four-trigger luminosity patch](../normalization/trigger_luminosity.patch)
in the disposable analysis checkout before running the campaign or reading its
merged output. The [study setup](../README.md) includes the value check.

The verified four-path trigger OR covers 109,288.889528 pb⁻¹ in 472 runs.
Another 653.723 pb⁻¹ across three 2024C runs has unknown trigger status. The
exposure is before any stream-specific coverage requirement. The paired
efficiency is conditional on the simulated trigger menu and generated channel.

## Luminosity inputs and calculation

Use BRIL 3.9.4 with Frontier access. In a scratch directory put the
[annual golden JSON and B–I era masks](https://cms-service-dqmdc.web.cern.ch/CAF/certification/Collisions24/)
and the [pinned physics normtag](https://github.com/CMS-LUMI-POG/Normtags/blob/935b8af8ef9105117da41f1a58f1587f9ebf97f3/normtag_PHYSICS.json).
Name the annual file `golden.json`, the normtag `normtag.json`, and the era
files `2024B_Golden.json` through `2024I_Golden.json`. Use the certification
snapshot from August 4, 2026 (annual SHA-256
`32572466413b0b2ee72ebe18b1e556e7e083f550e74e596830be4f10aa25bf9d`).
The era files provide the run labels. The annual mask defines the certified
lumisections.

```bash
tar -czf era-masks.tgz 2024[B-I]_Golden.json
brilcalc lumi -c web -i golden.json --normtag normtag.json -u /pb --byls \
  --output-style csv --precision 15f -o lumi.csv
python "$study/normalization/luminosity/query_prescales.py"
gzip -k normtag.json prescales.csv lumi.csv
python "$study/normalization/luminosity/summarize.py"
```

Here `$study` is the absolute path to this repository's
`sidm/studies/run3_task3`. The script requires certified,
calibrated and CMS-running lumisections with known trigger status. It verifies
that the effective prescales of the four paths agree in every included
interval. Each lumisection with the OR enabled contributes once to
`by-era.csv`. `verified-or-all-active.json` preserves all enabled
lumisections, including zero or negative recorded-luminosity entries.
`verify_cli.py` can also compare a `cli-checks.tgz` archive of independent
BRIL CSVs. Include per-run `brilcalc trg --prescale` CSVs named
`check-trg-*.csv` and the corresponding direct trigger-luminosity CSV named
`check-trigger-lumi.csv`.

## Rates and efficiencies

Use the [paired study](../paired/README.md) to create `$raw`, which
contains `coverage.csv`, `cutflows.csv`, `raw-yields.csv` and
`selected-event-ids.csv`. Prefer the eight-point coverage CSV with the
`sample` column. For the model calculation expose DarkCast v2.1 on
`PYTHONPATH` alongside the SIDM checkout using its
[official release](https://gitlab.com/darkcast/releases/-/tree/5a2a53a8984827be06e2939e6c3705f79d180048).
Keep the generated CSVs in scratch.

```bash
mkdir -p "$norm"
python "$study/normalization/check_trigger_bits.py" "$raw" > "$norm/trigger-bits.jsonl"
python "$study/normalization/efficiencies.py" "$raw" "$norm"
python "$study/normalization/model_factors.py" "$raw/coverage.csv" "$norm/model"
python "$study/normalization/conditional_yields.py" "$lumi/by-era.csv" \
  "$norm/model/channel-factors.csv" "$norm/efficiencies.csv" "$norm/conditional-yields.csv"
```

The trigger check requires positive unit generator weights in both formats and
identical four-bit masks by event. The two resulting efficiencies use the
count of stored generated events and the unit generator-filter efficiency.
Their statistical intervals use Wilson's one-sigma convention. In CMSSW with
FWLite, `generator/read_runs.py coverage.csv` inspects the paired AODSIM siblings
and the production-card records. `generator/check_flavor.py coverage.csv`
checks the forced light-lepton topologies in the EXONanoAOD generator branches.

The 1 fb reference uses a visible cross section for the forced generated
channel. The inclusive model rates are for the 750 GeV mediator benchmark at
13.6 TeV, per unit parent branching fraction into two dark photons. Apply
(B_\mu^2) in the generated 4μ channel and (2B_eB_\mu) in the generated
2μ2e channel. This applies even when an event enters the other reconstructed
channel. The 1,000 GeV mass evaluates the mediator-like pole in the original
theory calculation. Its physical bound-state normalization is left blank.
The conditional tables use the same simulated acceptance in every era.
