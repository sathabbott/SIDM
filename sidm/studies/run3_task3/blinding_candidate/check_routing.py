"""Check route behavior with stubbed Coffea I/O and a synthetic-only file list."""
from contextlib import redirect_stdout
import io
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import blinding_fixture as fixtures
from coffea.util import load

worker = fixtures.run_sidm_chunk


def main():
    """Existing simulation and historical data retain their ordinary worker path."""
    cases = ((False, "2024", False, True), (True, "2018", True, True), (True, "2024", True, False))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        simulated = "root://example.invalid//store/synthetic/fixture.root"
        manifest = path / "filelist.txt"
        manifest.write_text(f"{simulated}\n")
        for number, (is_data, year, allow, passes) in enumerate(cases):
            output = path / f"{number}.coffea"
            args = ["worker", "--sample", "SyntheticFixture", "--filelist", str(manifest),
                    "--output", str(output), "--corrections", "none"]
            if allow:
                args.append("--allow-data")
            metadata = dict(is_data=is_data, year=year, skim_factor=1.0)
            runner = SimpleNamespace(run=lambda *args, **kwargs: {
                "processed": [SimpleNamespace(filename=simulated, entrystop=4)], "out": {}, "exception": 0,
            })
            with patch.object(sys, "argv", args), \
                    patch.object(worker, "sample_metadata", return_value=(metadata, "synthetic fixture")), \
                    patch.object(worker.processor, "Runner", return_value=runner) as runner_init, \
                    redirect_stdout(io.StringIO()):
                try:
                    worker.main()
                except SystemExit:
                    assert not passes
                else:
                    assert passes
            assert output.exists() == passes and runner_init.called == passes
            if passes:
                assert load(str(output))["processed"][0].entrystop == 4
                assert runner_init.call_args.kwargs["skipbadfiles"] is True
    print("PASS ordinary 2024 simulation and 2018 data routing stubs; registered 2024 data requires the blinded route.")
    if len(sys.argv) > 1:
        from check_candidate import seed

        channel, sample, nominal_a = fixtures.SAMPLES[0]
        events = seed(Path(sys.argv[1]), sample, nominal_a, 218)
        events.metadata["is_data"] = False
        fixtures.shape_tools.dt.use_campaign("systematics_v4")
        processor = fixtures.sidm_processor.SidmProcessor([channel], ["abcd_limits_data"], corrections=None)
        result = processor.process(events)["SyntheticFixture"]
        assert result["metadata"]["n_evts"] == 4
        assert result["cutflow"][channel].rows["pass triggers"]["raw"] == 2
        counts = fixtures.region_yields(result, channel, "iso_iso")
        assert counts["A"] == 1 and counts["C"] == 1
        print("PASS ordinary 2024 simulation retains one trigger-passing A event and one trigger-passing C event.")


if __name__ == "__main__":
    main()
