"""Check the Run 3 electron ID menu, thresholds and required ntuple fields."""

import unittest

import awkward as ak
import numpy as np

from sidm.definitions.cuts import winter22_tuned_electron_id
from sidm.tools.sidm_processor import SidmProcessor


class TestRun3ElectronID(unittest.TestCase):
    """Use synthetic electrons to test decisions at precise boundaries."""

    def setUp(self):
        self.processor = SidmProcessor(["SR_2mu2e"], [], corrections=None)
        self.electrons = ak.Array([[{
            "eta": 0.0, "deltaEtaSC": 0.0, "mvaNoIso": -0.93, "mvaFall17V2noIso_WPL": False,
        }]])

    def test_cut_menu_and_repeated_years(self):
        """The default depends on each chunk's year, including when years alternate."""
        for year, expected in (("2024", "Winter22NoIsoTuned"), ("2018", "MVANonIsoWPL"),
                               ("2024", "Winter22NoIsoTuned")):
            with self.subTest(year=year):
                cuts = self.processor.build_cuts()
                self.processor.resolve_electron_id(cuts, year, self.electrons)
                self.assertEqual(cuts["SR_2mu2e"]["obj"]["electrons"],
                                 ["pT > 10 GeV", "|eta| < 2.4", expected, "eta-phi_veto"])

    def test_default_and_wpl_field_availability(self):
        """Both 2024 input schemas use the tuned cut, which does not require WPL."""
        reference = ak.without_field(self.electrons, "mvaFall17V2noIso_WPL")
        for electrons in (reference, self.electrons):
            cuts = self.processor.build_cuts()
            self.processor.resolve_electron_id(cuts, "2024", electrons)
            self.assertIn("Winter22NoIsoTuned", cuts["SR_2mu2e"]["obj"]["electrons"])
        with self.assertRaisesRegex(ValueError, "Electron_mvaNoIso"):
            self.processor.resolve_electron_id(self.processor.build_cuts(), "2024",
                                               ak.without_field(reference, "mvaNoIso"))

    def test_explicit_wpl(self):
        """WPL is an explicit cross-check and is required only when requested."""
        wpl = SidmProcessor(["SR_2mu2e"], [], corrections=None, electron_id="fall17v2_wpl")
        cuts = wpl.build_cuts()
        wpl.resolve_electron_id(cuts, "2024", self.electrons)
        self.assertIn("MVANonIsoWPL", cuts["SR_2mu2e"]["obj"]["electrons"])
        with self.assertRaisesRegex(ValueError, "Electron_mvaFall17V2noIso_WPL"):
            wpl.resolve_electron_id(wpl.build_cuts(), "2024",
                                    ak.without_field(self.electrons, "mvaFall17V2noIso_WPL"))
        with self.assertRaisesRegex(ValueError, "electron_id"):
            SidmProcessor(["SR_2mu2e"], [], corrections=None, electron_id="unknown")

    def test_pinned_or_disabled_id(self):
        """A custom cut naming WPL, or no ID cut, preserves its existing meaning."""
        for requested in (["MVANonIsoWPL"], []):
            cuts = self.processor.build_cuts()
            cuts["SR_2mu2e"]["obj"]["electrons"] = requested.copy()
            self.processor.resolve_electron_id(cuts, "2024", self.electrons)
            self.assertEqual(cuts["SR_2mu2e"]["obj"]["electrons"], requested)

    def test_pinned_2024_wpl_requires_the_stored_decision(self):
        """A custom 2024 WPL cut stops if the ntuple lacks WPL, unlike legacy handling."""
        reference = ak.without_field(self.electrons, "mvaFall17V2noIso_WPL")
        cuts = self.processor.build_cuts()
        cuts["SR_2mu2e"]["obj"]["electrons"] = ["MVANonIsoWPL"]
        with self.assertRaisesRegex(ValueError, "Electron_mvaFall17V2noIso_WPL"):
            self.processor.resolve_electron_id(cuts, "2024", reference)
        self.processor.resolve_electron_id(cuts, "2018", reference)

    def test_bin_and_score_boundaries(self):
        """Equality uses the next eta bin and fails the score cut."""
        inner, middle, outer = -0.9932934641838074, -0.8825244009494781, -0.9643551409244537
        eta = [0.2, 0.2, -0.8, 0.8, 0.8, 1.479, -1.479, 1.479, 0.79, np.nan, 0.2, 0.2]
        score = [inner, np.nextafter(inner, np.inf), -0.95, middle, np.nextafter(middle, np.inf),
                 -0.93, outer, np.nextafter(outer, np.inf), -0.93, 1.0, np.inf, None]
        delta_eta_sc = [0.0] * len(eta)
        delta_eta_sc[8] = 0.02
        electrons = ak.zip({"eta": [eta], "deltaEtaSC": [delta_eta_sc], "mvaNoIso": [score]})
        self.assertEqual(ak.to_list(winter22_tuned_electron_id({"electrons": electrons})),
                         [[False, True, False, False, True, True, False, True,
                           False, False, False, False]])

    def test_stored_float32_eta_is_added_in_float64(self):
        """A sum that rounds onto 0.8 in float32 belongs below the fitted boundary."""
        eta = ak.values_astype(ak.Array([[0.79999995]]), np.float32)
        delta_eta_sc = ak.values_astype(ak.Array([[0.00000004]]), np.float32)
        electrons = ak.zip({"eta": eta, "deltaEtaSC": delta_eta_sc, "mvaNoIso": [[-0.94]]})
        self.assertEqual(ak.to_list(winter22_tuned_electron_id({"electrons": electrons})), [[True]])


if __name__ == "__main__":
    unittest.main()
