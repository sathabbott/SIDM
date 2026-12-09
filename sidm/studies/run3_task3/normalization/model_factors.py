# -----------------------------------------------------------------------------
# model_factors.py
# Evaluate the AN-23-107 production benchmark and visible decay probabilities.
# -----------------------------------------------------------------------------
import argparse
import csv
import sys
from pathlib import Path
from unittest.mock import patch

import darkcast  # pylint: disable=import-error  # DarkCast v2.1
import numpy as np

from sidm import BASE_DIR

THEORY = Path(BASE_DIR) / "studies/pseudoscalar_xsec"
sys.path.insert(0, str(THEORY))
from sidm.studies.pseudoscalar_xsec import pseudoscalar_xsec as physics
from sidm.studies.pseudoscalar_xsec.mstwpdf import MSTWPDF

ALPHA_D = 0.2
MEDIATOR_GEV = 750.0


def production(pdf, mass):
    """Read the chosen pole and evaluate the legacy and one-swap cross sections."""
    mass_dm = physics.mdm_from_mb(mass, ALPHA_D)
    parameters = (mass_dm, MEDIATOR_GEV, 1, ALPHA_D, 1, 1)
    legacy_poles = physics._eigen(*parameters[:-1])
    _, bound_sq, _, _ = legacy_poles
    gamma_a = physics.gamma_A(MEDIATOR_GEV, 1, 1)
    gamma_b = (ALPHA_D ** 5 / 4) * (2 * mass_dm)
    mix = ALPHA_D ** 3 * mass_dm ** 2 / (8 * np.pi)
    matrix = np.array([
        [MEDIATOR_GEV ** 2 - 1j * MEDIATOR_GEV * gamma_a, -mix],
        [-mix, (2 * mass_dm) ** 2 - 1j * (2 * mass_dm) * gamma_b],
    ])
    eigenvalues, eigenvectors = np.linalg.eig(matrix)
    legacy_index = int(np.argmin(abs(eigenvalues.real - bound_sq)))
    bound_content = abs(eigenvectors[1, legacy_index]) ** 2
    rates = {}
    for energy in (13_000, 13_600):
        with patch.object(physics, "S", energy**2):
            rates[energy] = physics.breakdown(pdf, *parameters)["sigma_total"]
    if bound_content < 0.5:
        mediator_sq, bound_sq, mediator_width, bound_width = legacy_poles
        swapped = (bound_sq, mediator_sq, bound_width, mediator_width)
        with patch.object(physics, "S", 13_600**2), patch.object(physics, "_eigen", return_value=swapped):
            swap_rate = physics.total_xsec(pdf, *parameters)
    else:
        swap_rate = None
    return rates, np.sqrt(bound_sq), bound_content, swap_rate


def write_table(path, rows):
    """Save a diagnostic table with stable field order."""
    with path.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    """Write channel factors and keep the unsupported pole out of model yields."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    with args.coverage.open(encoding="utf8", newline="") as handle:
        samples = {row["point"]: row["sample"] for row in csv.DictReader(handle)}
    pdf = MSTWPDF(str(THEORY / "mstw2008nnlo.00.dat"))
    model = darkcast.Model("dark_photon")
    poles, factors = {}, []
    for point, sample in sorted(samples.items()):
        channel, bound, dark, lifetime = sample.replace("p", ".").split("_")
        mass = float(bound.removesuffix("GeV"))
        if mass not in poles:
            rates, pole, content, alternative = production(pdf, mass)
            poles[mass] = dict(nominal_mB_GeV=mass, analysis_13TeV_fb=rates[13_000],
                               analysis_13p6TeV_fb=rates[13_600], pole_used_GeV=pole,
                               pole_bound_state_component_sq=content,
                               swapped_pole_13p6TeV_fb=alternative)
        dark_mass = float(dark.removesuffix("GeV"))
        electron = model.bfrac("e_e", dark_mass)
        muon = model.bfrac("mu_mu", dark_mass)
        if channel == "4Mu":
            probability = muon**2
        elif channel == "2Mu2E":
            probability = 2 * electron * muon
        else:
            raise ValueError(f"Unsupported generated channel {channel}")
        pole = poles[mass]
        rate = pole["analysis_13p6TeV_fb"]
        supported = pole["pole_bound_state_component_sq"] > 0.5
        factors.append(dict(point=point, generated_channel=channel, nominal_mB_GeV=mass,
                            mZd_GeV=dark_mass, ctau_mm=float(lifetime.removesuffix("mm")),
                            analysis_13p6TeV_fb=rate, DarkCast_Be=electron, DarkCast_Bmu=muon,
                            channel_probability=probability,
                            conditional_channel_sigma_fb_per_B_to_2Zd=rate*probability if supported else None,
                            production_pole_check="pole_ok" if supported
                            else "mediator_like_pole_used"))
    write_table(args.output / "production-poles.csv", [poles[mass] for mass in sorted(poles)])
    write_table(args.output / "channel-factors.csv", factors)


if __name__ == "__main__":
    main()
