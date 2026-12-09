# 2024 MiniAOD and EXONanoAOD signal comparison

Compare the AOD-derived EXONanoAOD reference to flat ntuples built from the **same simulated events** in MiniAOD. Use the [scale-20 ntuple maker](https://github.com/murtaza-safdari/SIDM/tree/70a166f16269570aef9ce65b11c7cfbb10cbae88/sidm/studies/run3_miniaod_ntuples). Both formats use the tuned Winter22 electron ID. The reference uses the scoped DSA segment estimate and the MiniAOD-made ntuples use the native count.

For the weighted signal campaigns, start from a disposable analysis checkout.
From its root, apply the four-trigger exposure before packaging the workers.
Use the same checkout to merge and to read scaled outputs.

```sh
git apply --check sidm/studies/run3_task3/normalization/trigger_luminosity.patch
git apply sidm/studies/run3_task3/normalization/trigger_luminosity.patch
PYTHONPATH=. python -c 'from sidm.tools.utilities import get_lumi; print(get_lumi("2024"))'
```

The expected value is 109288.88952828577 pb⁻¹. The ordinary 2024 configuration
continues to require an explicit integrated luminosity.

The standard Condor tar command excludes all studies. For these campaigns,
package the worker dependencies explicitly after generating the input catalogs.
From the checkout root run

```sh
tar --exclude='__pycache__' --exclude='*.pyc' --exclude='*.root' \
    -czf condor/sidm_code.tar.gz \
    sidm/__init__.py sidm/configs sidm/data sidm/definitions sidm/tools \
    sidm/studies/limit_plotting/{shape_tools,datacard_tools}.py \
    sidm/studies/run3_task3/{paired,electrons,background} \
    condor/run_sidm_chunk.py
```

| Calculation | Code and inputs |
|---|---|
| Electron-ID thresholds, comparison of event selections, and photon membership | [Electron and photon study](electrons/README.md) |
| Certified dimuon-trigger exposure and signal normalization assumptions | [Normalization](normalization/README.md) |
| Nominal and pileup-varied regions, cutflows, paired errors and shapes | [Paired signal analysis](paired/README.md) |
| Checks of the candidate 2024 systematic variations | [Systematic variations](systematics/README.md) |
| Survey of the full 2024 v2 signal grid and point selection | [Full-grid ranking](grid/README.md) |
| Generate ranked signal points, retain tiers, rebuild flat ntuples and compare tracks | [Regeneration and paired checks](regeneration/README.md) |
| Dimuon Drell–Yan and dileptonic top simulation, HLT prefilter and signed-weight projections | [Background simulation](background/README.md) |
| Compare nominal region A and invariant-mass bins across cohorts | [Final summaries](summary/README.md) |
| Proposed pre-output collision-data veto, with synthetic tests | [Blinding candidate](blinding_candidate/README.md) |

The original comparison uses 52 matched file pairs over eight hypotheses.
The ranked exercise uses 49 new pairs over seven hypotheses, with both forced
decay channels at each point. The summarizers check event membership in both
reconstructed channels and mass-bin migrations among events selected in both formats.

Use the reference exposure and candidate calibrations with the qualifications in the individual studies. The ranking orders simulated yields under stated normalization assumptions. The comparison leaves production calibration choices, the signal branching and pole interpretation, background completeness, and collision-data use open. The offline veto is a separate simulation-tested patch.
