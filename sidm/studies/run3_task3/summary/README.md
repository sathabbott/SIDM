# Matched signal yields and mass-bin migrations

Run these scripts with standard Python 3. Supply a label and the paired collector's results directory for each disjoint simulation cohort. Use the full sample name as the point label for regenerated samples. The efficiencies table maps the short names of the original eight points to generated sample names.

```sh
python region_a_summary.py --efficiencies "$norm/efficiencies.csv" \
    --ranking "$grid/grid-reference-ranking.csv" --output "$out" \
    --cohort original_eight "$eight" --cohort ranked "$ranked"
python mass_migrations.py --output "$out" \
    --cohort original_eight "$eight" --cohort ranked "$ranked"
```

The region-A join uses `coverage.csv`, `regions.csv` and `paired-differences.csv`. It verifies the raw counts against common and exclusive event sets and compares the same generated sample to its independent v2 result. Each sample has a row per reconstructed channel. Count its generated events once when combining channels. The default exposure is 109.28888952828577 fb⁻¹.

The mass check reads `mass-shapes.csv` and `selected-ids.csv`. It keys events by sample, reconstructed channel, chunk, run, luminosity block and event. It recomputes each sum of weights and squared weights in both ABCD planes for the uncorrected and three pileup choices. It reports events that change region or mass bin and the corresponding bin differences, with errors from the per-event paired differences.
