# =============================================================================
# check_flavor.py | Verify forced decays in the matched 2024 signal.
# The particle and mother definitions follow Murtaza's v2_census/identity_files.py.
# Pass the raw study's coverage.csv, using the EXONanoAOD member of each pair.
# =============================================================================
import csv
import sys

import awkward as ak
import uproot

writer = csv.writer(sys.stdout)
writer.writerow(["point", "chunk", "events", "two_Zd", "four_muons", "two_muons_two_electrons"])
with open(sys.argv[1]) as stream:
    for row in csv.DictReader(stream):
        path = row["EXONanoAOD"]
        if "/SIDM/Data/" in path:
            raise ValueError("This study requires simulation files.")
        with uproot.open(path) as handle:
            particles = handle["Events"].arrays(["GenPart_pdgId", "GenPart_genPartIdxMother"])
        pid = abs(particles.GenPart_pdgId)
        mother = particles.GenPart_genPartIdxMother
        parent_pid = ak.where(mother >= 0, pid[ak.where(mother >= 0, mother, 0)], 0)
        n_zd = ak.sum((pid == 32) & (parent_pid == 35), axis=1)
        daughters = (parent_pid == 32) & (pid != 32)
        n_mu = ak.sum(daughters & (pid == 13), axis=1)
        n_e = ak.sum(daughters & (pid == 11), axis=1)
        assert ak.all(n_zd == 2) and ak.all(ak.sum(daughters, axis=1) == 4), path
        four_mu = int(ak.sum(n_mu == 4))
        mixed = int(ak.sum((n_mu == 2) & (n_e == 2)))
        n = len(pid)
        assert n == int(row["events"]) == four_mu + mixed, path
        assert (mixed if "BsTo2DpTo2Mu2E" in path else four_mu) == n, path
        writer.writerow([row["point"], row["chunk"], n, int(ak.sum(n_zd == 2)), four_mu, mixed])
