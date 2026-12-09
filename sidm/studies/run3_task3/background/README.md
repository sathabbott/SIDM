# 2024 background simulation checks

These scripts study central 2024 Drell–Yan dimuon (DY) and dileptonic top-pair
(TT) simulation. The exact MiniAOD and NanoAOD dataset names are in
[DY.datasets](DY.datasets) and [TT.datasets](TT.datasets).

Run Python analysis from the SIDM repository root in the environment described
in the [repository README](../../../../README.md). Set `PYTHONPATH=.` when running
without an editable install. Supply your own simulation file paths and output
workspace. Keep staged files, manifests with storage paths, framework logs and
generated reports outside the source checkout.

## Make the HLT-first simulation stream

1. Build CMSSW 16.0.10 under EL8 and use the
   [pinned MiniAOD maker](https://github.com/murtaza-safdari/SIDM/tree/70a166f16269570aef9ce65b11c7cfbb10cbae88/sidm/studies/run3_miniaod_ntuples).
   See its CMSSW README for the build, CMSSW tarball and maker worker.
2. Put your shortlists of central DAS MiniAOD files in a fresh working directory as
   `DY.mini.files` and `TT.mini.files`. Run
   `bash prepare_maker_pilots.sh WORK BUILD_ROOT MAKER_STUDY` in the EL8 environment.
   `BUILD_ROOT/build/CMSSW_16_0_10/src` is the built CMSSW area and
   `MAKER_STUDY` is the pinned maker study directory. The source pilot used
   the first DY and second TT list entries. The script generates 5,000-event
   jobs using the production layout, matcher scale 20 and process `SIDMNANO`.
3. Prepare the DY same-input replay with
   `bash prepare_hlt_replay.sh WORK EXPECTED_TRIGGER_COUNT`. The expected count
   comes from the full same-input maker file. The four-path displaced-muon
   high-level trigger (HLT) OR runs before NanoAOD production. Use
   `verify_hlt_replay.py UNFILTERED REPLAY OUTPUT --expected COUNT` to
   compare the filtered file against the exact selected IDs and signed weights.
4. For the extension, `select_extension_files.py WORK MANIFEST.csv` takes
   the supplied `DY.mini.files` and `TT.mini.files` lists as exclusions. Put the
   dataset-name files in `WORK` and the DAS JSON file records in
   `WORK/extension_catalog/{DY,TT}.json` with dataset and block names, file
   validity, event counts and Adler-32 checksums. The selector takes ten
   valid files from distinct blocks per process by ordering the SHA-256
   hashes of their LFNs. For the exact historical cohort, supply its frozen
   manifest or original DAS records and pilot exclusions.
5. Run `prepare_prefilter_campaign.py WORK BATCH MANIFEST.csv` with the
   unfiltered and replay templates and original maker wrapper in `WORK`.
   Each job keeps a separate ROOT ledger with a weight and event identity
   for **every** processed event. The ordinary NanoAOD output keeps the
   HLT-pass events. Follow the maker's instructions for executing the
   generated campaign. The generator scripts here prepare files and
   configurations.
6. With outputs and maker logs under `BATCH/out/`, run
   `verify_prefilter_batch.py BATCH`. A single-file campaign also accepts
   `--unfiltered-reference FILE` for the exact unfiltered comparison.
   Verification checks event coverage, HLT decisions, signed weights and
   duplicate identities. It writes the full and retained sums of weights,
   sums of squared weights and sign counts under `BATCH/verified/`.

## Electron ID, electromagnetic jets and nominal region A

- `compare_central_child.py REBUILT CENTRAL OUTPUT` cross-checks electron multiplicities and
  branch values on same-event MiniAOD-made and central NanoAOD
  rows.
- `check_background.py SAMPLE INPUT THRESHOLDS OUTPUT` measures the electron
  IDs in an existing NanoAOD or the rebuilt simulation. Use the
  [study thresholds](../electrons/thresholds.json) and the
  [electron and photon study drivers](../electrons/README.md). Use
  `--full-selection` on a rebuilt sample to trace jet composition and photon
  recovery through the working analysis selection. `summarize_background.py`
  collects the JSON pilot outputs.
- For a bounded per-file test, use `--coffea` with rebuilt input and a
  `DY_2024` or `TT_2024` label. This driver records all four electron ID
  variations and the nominal 4μ and 2μ2e region-A keys from the ordinary
  analysis processor and its ABCD histogram.
- For the filtered batch, start in a scratch analysis checkout and apply
  [analysis_campaign.patch](analysis_campaign.patch). Run
  `prepare_prefilter_analysis.py CHECKOUT MANIFEST.csv root://HOST//store/PATH`
  where the verified skim files are staged under `maker/` at that URL. Run
  `python condor/campaign.py background_prefilter_2024 jobs` in the checkout
  to prepare one file per job. Package that scratch checkout and use
  `submit`, `status` and the usual retry checks from the
  [Condor guide](../../../../condor/README.md). Bring the finished diagnostic
  chunks into `BATCH/analysis_chunks/` for the study collector.
- Run `collect_prefilter_analysis.py BATCH BATCH/analysis_chunks/*.coffea`
  to check one receipt per maker file and compare the signed weights and event
  keys before collecting counts. Use `project_nominal_background.py BATCH
  --exposure-pb 109288.889528` for the study projections. Generator-only
  and pileup-reweighted selected sums use the same full signed denominator
  from the ledger. The pileup calculation needs the configured 2024 payload.

## Generator rate

In the CMSSW 16.0.10 runtime, run
`cmsRun generator/gen_xsec_cfg.py MANIFEST.csv DY all` and repeat with `TT`.
Pass a comma-separated list of manifest job names to check either five-file
group separately.
Run `python generator/read_generator_products.py MANIFEST.csv SAMPLE OUTPUT.json`
to read the per-run LHE header and independent lumi products.

The exact generator requests are
[GEN-RunIII2024Summer24wmLHEGS-00013](https://cms-pdmv-prod.web.cern.ch/mcm/public/restapi/requests/get/GEN-RunIII2024Summer24wmLHEGS-00013)
for DY and
[GEN-RunIII2024Summer24wmLHEGS-00006](https://cms-pdmv-prod.web.cern.ch/mcm/public/restapi/requests/get/GEN-RunIII2024Summer24wmLHEGS-00006)
for TT. Extract the cards and POWHEG integration statistics from the gridpacks
named in those requests. Supply them as
`gridpack-{DY,TT}-powheg.input` and `gridpack-{DY,TT}-pwg-stat.dat`.
Run `project_generation.py BATCH/analysis_results/nominal-A-projection.csv
GRIDPACK_INPUTS OUTPUT_DIRECTORY` from the `generator/` directory, or use its
full path from the repository root.

The DY projection uses the 50–120 GeV dimuon rate already in the card. The
TT projection scales the inclusive LHE rate and its integration error by
`(3 × B(W → eν))²` from the card. Template statistical errors use the selected
sum of squared weights. Cross-section conventions, broader background coverage
and production normalization are analysis choices still to be settled.
