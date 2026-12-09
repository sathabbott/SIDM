# Electron ID and photon recovery in 2024 signal simulation

Compare the tuned Winter22 score, WP80, WP90, Fall17V2 WPL and ID off in matched 2μ2e simulation. Only the MiniAOD-made ntuples contain the Fall17V2 decision. Fit the score to reconstructed electrons linked to dark-photon daughters, after the electron preselection. The fit pools three samples and matches the WPL pass count separately in three supercluster pseudorapidity bins. Photon recovery follows original photon indices through clustering and into the selected electromagnetic jet.

Run from the repository root with the SIDM analysis environment. Use `PYTHONPATH=.` when working from a checkout. Supply a CSV with columns `point,chunk,reference,rebuilt,events` and one row per matched file pair. The fit labels are `0p2`, `2p0` and `19p0` in mm. The first two samples have masses (1000, 0.25) GeV and the third has (500, 1.2) GeV. For the original study use the 26 chunk identifiers in [chunks.csv](chunks.csv) and the scale-20 ntuple maker. Set the two file locations to your simulation products.

```sh
e=sidm/studies/run3_task3/electrons
export PYTHONPATH=.
python "$e/verify_inputs.py" input.csv --output matched.csv
python "$e/extract_electrons.py" matched.csv "$out/electrons"
python "$e/check_tables.py" "$out/electrons"
python "$e/fit_thresholds.py" "$out/electrons/electrons.csv.gz" "$out/fit"
python "$e/plot_efficiency.py" "$out/fit"
```

[thresholds.json](thresholds.json) gives the three frozen cuts. Compare the newly fitted values before using them in the yield worker. Set `out` to an existing writable directory outside the checkout. A one-file test accepts `--format EXONanoAOD` or `--format MiniAOD`.

```sh
python "$e/run_electron_id_yields.py" "$input" "$sample" "$out/pilot.json" --format MiniAOD
```

Use a disposable checkout for each full study campaign. Apply [campaign.patch](campaign.patch) there, generate one catalog with the configured name, then follow the [Condor campaign instructions](../../../../condor/README.md) to package, submit, check skipped inputs and collect the per-job outputs. Include the study directory in the code tarball. The patch dispatches on the generated simulation catalog after the data guard. In the commands below, `repo` is the disposable checkout and `eos` is the writable /store destination. Use one checkout for `electron_id` and a second for `membership` so each lookup resolves to one study catalog.

```sh
git -C "$repo" apply sidm/studies/run3_task3/electrons/campaign.patch
python "$e/prepare_yield_campaign.py" "$repo" matched.csv "$eos" electron_id
# In the second disposable checkout, repeat with membership as the final argument.
```

Run each generated reference and rebuilt campaign. The study workers save per-file event keys and constituents as Coffea objects. Use the respective `chunks` directories for the collectors. The composition collector checks the earlier raw yields and identities. When producing both from the same run, `collect_yield_results.py` makes the comparator table.

```sh
python "$e/collect_yield_results.py" matched.csv "$ref_chunks" "$mini_chunks" "$out/yields" --thresholds "$e/thresholds.json"
python "$e/collect_composition.py" matched.csv "$ref_chunks" "$mini_chunks" "$e/thresholds.json" "$out/yields" "$out/composition/results"
python "$e/compare_composition.py" "$out/composition/results/composition_event_ids.csv" "$out/yields/selected_event_ids.csv" "$out/composition_transitions.csv"
python "$e/collect_membership.py" matched.csv "$out/electrons/electrons.csv.gz" "$out/yields/selected_event_ids.csv" "$membership_root" "$out/membership"
python "$e/check_photon_links.py" matched.csv "$out/electrons/electrons.csv.gz" "$out/raw-photon-links.csv"
python "$e/check_selected_probes.py" "$out" "$out"
```

The membership root contains `membership_reference/chunks` and `membership_rebuilt/chunks`. The probe denominator counts WPL-pass, WP90-fail signal electrons, including rows with no nearby photon. The numerator requires the associated photon at ΔR < 0.025 to survive photon selection and appear among the constituents. A separate column checks whether the photon reaches the region-A jet. Reciprocal stored electron/photon links check the reconstructed association.
