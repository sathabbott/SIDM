# Comparison with independent old-v2 simulation

Use the eight-point [paired study](../README.md), the verified full-v2 grid
exports and the original 2024 v2 census. The census is a gzip CSV with
`era,sample,url,events` columns. Its sample keys are the v2 production directory
names. The eight matched points and the 114,000 old-v2 events at those points
had zero common generator fingerprints in the study.

Run from the repository root with the SIDM environment active.

```bash
study=sidm/studies/run3_task3
python "$study/paired/old_v2/prepare.py" "$work/paired" "$norm/efficiencies.csv" \
  "$work/coverage.csv" "$grid/sample-inventory.csv" "$comparison"
python "$study/paired/old_v2/check_overlap.py" "$comparison/original-inputs.csv" \
  "$grid/sample-inventory.csv" "$census" "$comparison"
python "$study/grid/export_mass_shapes.py" "$grid" "$eos_grid_prefix" "$requests" \
  "$comparison" --samples "$study/paired/samples.txt"
python "$study/paired/old_v2/compare_original.py" "$work/paired" "$grid" "$ranks" "$comparison"
```

Use the combined grid rank CSV with `sample,reconstructed_channel,rank_raw,rank_nominal`
for `$ranks`. See the [grid workflow](../../grid/README.md) for the grid exports
and EOS prefix. With `--samples`, the export reads the eight exact catalog names
with no need for regenerated request files. The comparison reports old-v2
ranks, pre-luminosity yields divided by generated counts, and independent
finite-simulation errors only where fingerprint checks establish independence.
