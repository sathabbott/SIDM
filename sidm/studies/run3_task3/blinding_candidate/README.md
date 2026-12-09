# Offline region-A veto candidate for 2024

[candidate.patch](candidate.patch) is a study patch for review. It applies to
this branch's 2024 worker and paired simulation tracing changes. Apply it
only in a separate scratch checkout for the synthetic tests below. The branch
leaves the ordinary production worker active.

The candidate requires explicit opt-in, an exact registered 2024 data catalog
route and a separate control selection. It certifies lumisections, builds the
nominal analysis pair in both channels and removes their offline region-A
union before the requested control selection. The classification uses the
nominal ABCD selection independently of HLT decisions. Missing inputs,
invalid masks or incomplete file processing stop the worker before it saves
the chunk. The saved output and its entry counts cover retained events.
The collector gets file coverage without the original entry ranges.

## Reproduce the simulation-backed fixtures

Use the environment in the [repository README](../../../../README.md). From
a scratch checkout root, run `git apply --check` and then `git apply` on
`sidm/studies/run3_task3/blinding_candidate/candidate.patch`.

Make a fresh work directory outside the checkout. Supply these two previously
matched, MiniAOD-made `s000` **simulation** inputs. The fixture clones the specified
events, assigns synthetic run and event identifiers, and supplies its own
certification and HLT bits. It stubs worker I/O at the runner.

| Reconstruction | Simulation file name in the work directory | Nominal A / control event numbers |
| --- | --- | --- |
| 2μ2e | `2Mu2E_500GeV_1p2GeV_19p0mm.root` | 17 / 218 |
| 4μ | `4Mu_1000GeV_1p2GeV_0p96mm.root` | 3 / 149 |

```bash
study=sidm/studies/run3_task3/blinding_candidate
PYTHONPATH=. python "$study/check_candidate.py" "$WORK"
PYTHONPATH=. python "$study/check_routing.py" "$WORK"
```

The fixtures exercise both channels with passing and failing HLT bits, nominal
and alternate ABCD edges, required flags, failed routing, incomplete processing,
invalid masks, empty safe chunks and merges. They check that paired event
tracing cannot run through the blinded route, and that the ordinary MC route
can still fill region A.

Collision use remains subject to an approved nominal selection, datasets,
triggers, controls, variable and output choices, signal-contamination checks,
and end-to-end production validation. These fixtures use no collision files.
