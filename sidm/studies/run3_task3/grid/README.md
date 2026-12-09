# Rank the 2024 v2 EXONanoAOD signal grid

For scaled signal yields, apply the [four-trigger luminosity patch](../normalization/trigger_luminosity.patch)
in the disposable analysis checkout before running the campaign or reading its
merged output. The [study setup](../README.md) includes the value check.

This simulation study checks the full grid in both reconstructed channels. It
ranks nominal region A at a reference cross section of 1 fb for each generated
channel, then applies two conditional model scenarios. The full campaign
covered 180 samples, 4,896 input files and 3,888,000 generated events.

## Inventory and run the grid

1. Start from this analysis checkout and its [Coffea environment](../../../../README.md).
   Make a fresh work directory outside the checkout. In the commands below,
   `grid_work` is its absolute path and `grid` is the study directory. Set `v2_census` to
   `sidm/studies/run3_signal_validation/v2_census` from the pinned census checkout.

   ```bash
   grid="$PWD/sidm/studies/run3_task3/grid"
   cp sidm/configs/ntuples/signal_run3_v2_2024.yaml "$grid_work/v2-catalog.yaml"
   cp "$v2_census/results/v2_census.csv.gz" "$grid_work/v2-census.csv.gz"
   python "$grid/inventory.py" "$grid_work"
   ```

   Before the last command, supply two recursive `xrdfs ls -l -R` listings in
   `grid_work`. Save the v2 2024 directory named by the catalog to
   `v2-eos-listing.txt`. Concatenate the retained 2024 three-tier simulation
   and gridpack listings into `retained-and-generation-listing.txt`.
   The inventory checks the catalog, census and live sizes before writing
   `sample-inventory.csv`. Use the census study at commit `27598a2d`.
   [Pinned census](https://github.com/murtaza-safdari/SIDM/blob/27598a2d0980a2312b0f70319fe54a23df2e95a3/sidm/studies/run3_signal_validation/v2_census/results/v2_census.csv.gz)

2. Export `SIDM_TASK3_EOS` as your fresh writable EOS path under `/store/`.
   From this checkout, use the [standard campaign commands](../../../../condor/README.md#23-campaigns-from-one-yaml-config-campaignpy)
   with the YAMLs in [campaign/](campaign/). Pass the YAML path to
   `python condor/campaign.py` for each command.

   | Batch | Files per point | Files per job |
   | --- | ---: | ---: |
   | `pilot` | One file from each of two 500 GeV points | 1 |
   | `small` | 4 | 4 |
   | `large` | 120 | 24 |

   The configs use `SR_4mu` and `SR_2mu2e` with `abcd_limits`, the tuned
   Winter22 electron ID and the scoped EXONanoAOD segment-total estimate.
   Merged histograms carry uncorrected, nominal, pileup-up and pileup-down
   weights. This campaign uses 109288.88952828577 pb⁻¹ of trigger exposure.

3. Extract the two complete batches. Set `merged_prefix` to the local staged
   path (or EOS mount path) ending in `run3_v2_grid_20261208`, with the
   `_small/merged` and `_large/merged` directories next to each other.

   ```bash
   export PYTHONPATH="$PWD"
   for batch in small large; do
     python "$grid/extract_grid.py" "${merged_prefix}_${batch}/merged" \
       "$grid_work/v2-census.csv.gz" "$grid_work/sample-inventory.csv" \
       "$grid_work/$batch-results" --batch "$batch"
   done
   python "$grid/rank_grid.py" "$grid_work/sample-inventory.csv" \
     "$grid/model-poles.csv" "$grid/channel-factors.csv" "$grid_work" \
     "$grid_work/small-results/grid-yields.csv" "$grid_work/large-results/grid-yields.csv"
   python "$grid/plot_grid.py" "$grid_work"
   ```

   The extraction checks all processed ranges against the census, verifies
   the generated denominators and reverses the merge scaling before calculating
   efficiencies. It also checks the nominal region A result in both planes.
   Use the pilot only as a one-file check.

## Export the old-v2 mass comparison

```bash
python "$grid/export_mass_shapes.py" "$grid_work" "$merged_prefix" \
  "$grid/../regeneration/requests" "$grid_work"
```

This writes `old-v2-mass-shapes.csv` and its integral checks for both generated
channels at nine hypotheses. The eight nominal bins span 150 to 2500 GeV,
with overflow in the final bin. The exports include both ABCD planes, all
four regions, and explicit zero bins. For the same export over another
subset, pass `--samples` with one exact v2 catalog sample name per line.

## Read the rankings

- `grid-reference-ranking.csv` contains efficiency and expected events per
  1 fb of **generated-channel** cross section. Retain the generated channel
  when comparing its contributions to either reconstructed channel.
- `grid-conditional-model-ranking.csv` uses the 750 GeV mediator benchmark
  with the analysis-assigned pole and a second assignment by bound-state
  overlap. The 800 and 1000 GeV rates are conditional. The physical pole
  and its production rate still need review.
- The scenario uses DarkCast v2.1 on-shell electron and muon branching
  fractions at the three dark-photon masses. The two modes carry factors
  $B_\mu^2$ and $2B_e B_\mu$ conditional on the common branching fraction
  for the bound state to two dark photons.
  [DarkCast model](https://gitlab.com/darkcast/releases/-/blob/5a2a53a8984827be06e2939e6c3705f79d180048/darkcast/models/dark_photon.py)
- The ranking assumes the same background across signal hypotheses within a
  reconstructed channel. Expected limits still need the background model and
  accepted signal normalization.
