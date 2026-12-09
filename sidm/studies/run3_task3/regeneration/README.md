# Regenerate matched 2024 MiniAOD and EXONanoAOD

For scaled signal yields, apply the [four-trigger luminosity patch](../normalization/trigger_luminosity.patch)
in the disposable analysis checkout before running the campaign or reading its
merged output. The [study setup](../README.md) includes the value check.

The ranked study used 49 freshly generated chunks of 200 events over seven
mass and lifetime hypotheses in both forced decays. The paired analysis checks
4μ and mixed-channel region-A membership on the same 9,800 events. The
retained 1,000-event development
sample and the resource pilots have their own requests and comparisons.

## Generate and verify three tiers

1. Check out the [maker study at 70a166f](https://github.com/murtaza-safdari/SIDM/tree/70a166f16269570aef9ce65b11c7cfbb10cbae88/sidm/studies/run3_miniaod_ntuples).
   Use its `s4/` chain and the shared simulation gridpacks. From the analysis
   checkout, set `regen="$PWD/sidm/studies/run3_task3/regeneration"`.
   Supply the maker study path as `maker_study`, the EOS gridpack directory
   as `gridpacks`, a writable EOS directory under `/store/` as `generation_eos`
   and a fresh local scratch path as `batch_dir`.

   ```bash
   python "$regen/prepare_generation.py" "$maker_study/s4" "$batch_dir" \
     "$regen/requests/batch01.csv" "$generation_eos" --gridpacks "$gridpacks" --cpus 2
   (cd "$batch_dir" && condor_submit -dry-run generation.ads generation.sub)
   ```

   The original profile was four CPUs and 9,500 MB. A tested two-CPU
   profile used 7,500 MB and served most ranked jobs. The one-CPU pilot used
   6,000 MB. The chain sets PAT/NANO to four threads even with a smaller
   allocation. Use separate fresh destinations or fresh chunk tags for
   independent reruns. Each job uses the pinned CMSSW random-service
   `populate()` with OS entropy. Chunk tags identify outputs. The original
   seed integers were not recorded, so reruns draw fresh events.

2. With a valid Condor proxy, submit the prepared file from `batch_dir`.
   The pinned chain uses argument 8 `TEST=2` to keep AODSIM, MINIAODSIM and
   flat AOD-derived EXONanoAOD. It uses CMSSW_14_0_25 with
   `140X_mcRun3_2024_realistic_v26`, the Summer24 v26 premixing library and
   frozen 2024v14 HLT. The PAT/NANO step uses CMSSW_16_0_10 with
   `150X_mcRun3_2024_realistic_v2`.

3. Verify completed jobs before making the MiniAOD partner.

   ```bash
   python "$regen/verify_tiers.py" "$batch_dir" "$batch_dir" \
     "$regen/requests/batch01.csv" "$generation_eos"
   ```

   This uses the per-chunk `cksum/` and `logs/` from the pinned chain,
   checks the forced decay and generator-momentum uniqueness, and requires the
   same event keys and counts across the three tiers. It writes
   `verified-tiers.csv`. The retained cohort uses `verify_retained.py` with
   its original generation receipts and caller-supplied tier URLs.

## Make scale-20 partners

Build and package the pinned maker following its README. In the EL8 environment
set `cmssw_src` to the built `CMSSW_16_0_10/src` path and `cmssw_area` to the
packed CMSSW runtime archive.

```bash
bash "$regen/prepare_maker.sh" "$batch_dir" "$cmssw_src" "$maker_study/cmssw" "$cmssw_area"
(cd "$batch_dir/maker" && condor_submit job.sub cfgdir=jobs outdir=out area=cmssw_area.tgz)
```

The maker uses `mc2024`, `production`, window scale 20 and process `SIDMNANO`.
Once all outputs are back, run the following to check the framework reports,
native DSA segment provenance, matching event keys and uploaded checksums.

```bash
python "$regen/verify_maker.py" "$batch_dir" "$generation_eos"
```

Use the resulting `verified-manifest.csv` for the paired checks.

## Compare the same events and the independent grid

1. Use a separate disposable analysis checkout per batch. Set `campaign_work`
   to a fresh local directory and `analysis_eos` to a fresh writable EOS path.
   Replace the matched catalog only in that disposable checkout.

   ```bash
   python "$regen/paired/prepare.py" "$campaign_work" \
     "$batch_dir/verified-manifest.csv" batch01 "$analysis_eos"
   cp "$campaign_work/signal_run3_matched_2024.yaml" sidm/configs/ntuples/
   ```

   Run the [standard campaign commands](../../../../condor/README.md#23-campaigns-from-one-yaml-config-campaignpy)
   for both generated YAMLs, `task3_batch01_reference.yaml` and
   `task3_batch01_rebuilt.yaml`. Remake the worker archive with the staged
   catalog. Stage the merged Coffea files in a local directory `paired_inputs`
   with `reference/` and `rebuilt/` subdirectories. Each holds one
   `<sample>.coffea` per sample.

   ```bash
   python sidm/studies/run3_task3/paired/collect.py "$campaign_work/coverage.csv" \
     "$paired_inputs" "$paired_results"
   python "$regen/paired/verify.py" "$batch_dir/verified-manifest.csv" "$paired_results" "$analysis_eos"
   ```

   The verifier checks the covered source ranges and event keys, and writes
   the category and region-A migrations with the chunk tag in the key.

2. Use the [checked full v2 grid](../grid/README.md) as the independent
   comparison. The independence check requires the complete old sample at
   each hypothesis. Its fingerprint is the pair of generated dark-photon
   momenta. Compare the paired and old ensembles only once this check passes.

   ```bash
   python "$regen/paired/check_independence.py" "$batch_dir/verified-manifest.csv" \
     "$grid_work/sample-inventory.csv" "$grid_work/v2-census.csv.gz" "$campaign_work/independence.csv"
   python "$regen/paired/compare_grid.py" "$paired_results" "$grid_work/sample-inventory.csv" \
     "$campaign_work/independence.csv" \
     --grid-coverage "$grid_work/small-results/grid-coverage.csv" "$grid_work/large-results/grid-coverage.csv" \
     --grid-yields "$grid_work/small-results/grid-yields.csv" "$grid_work/large-results/grid-yields.csv"
   python "$regen/paired/compare_mass.py" "$paired_results" "$campaign_work/independence.csv" \
     "$grid_work/sample-inventory.csv" "$grid_work/old-v2-mass-shapes.csv"
   ```

## Check displaced standalone muon retention

Export `FROZEN_STUDY="$maker_study"` to use the pinned reference implementation.
Use a fresh `dsa_dir` with batch subdirectories named `batch01` and `batch02`.
Run the following for each batch, with `pairs=39` or `pairs=10` as appropriate.

```bash
dsa_batch="$dsa_dir/$batch"
mkdir -p "$dsa_batch"
python "$regen/ranked-dsa/verify_manifest.py" "$batch_dir" "$dsa_batch/verified-manifest.csv" --pairs "$pairs"
python "$regen/ranked-dsa/compare_objects.py" "$dsa_batch/verified-manifest.csv" "$dsa_batch/chunks"
python "$regen/ranked-dsa/compare_truth_distinct.py" "$dsa_batch/verified-manifest.csv" "$dsa_batch/truth-chunks"
```

Collect both batches. For the eventwise join, supply `--paired-results` with
one subdirectory per batch that contains `selected-id-migrations.csv`.
Use `summary/mass_migrations.py` with cohorts named `batch01` and `batch02`
and pass its output file with `--mass-migrations`.

```bash
python "$regen/ranked-dsa/collect_fresh.py" "$dsa_dir"
python "$regen/ranked-dsa/collect_truth_distinct.py" batch01 batch02 \
  --directory "$dsa_dir" --output "$dsa_dir/fresh"
```

The analysis-convention check agreed on 14,974 of 15,023 eligible displaced
standalone (DSA) tracks. The observed sample and sufficiently populated
transverse decay length bins passed their agreement thresholds. Both generated
samples at 800 GeV / 0.25 GeV / 0.0025 mm had a loss in truth-distinct retention
larger than the separate one-percentage-point guard. The analysis-convention
changes were −3.08 ± 1.25 percentage points in 4μ and −2.78 ± 2.78 percentage
points in 2μ2e, with uncertainty clustered by event.
