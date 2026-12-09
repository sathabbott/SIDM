# -----------------------------------------------------------------------------
# verify_manifest.py
# Pass only complete, verified ranked simulation manifests to compare_objects.
# -----------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path
import re
import shutil


def main():
    """Reconcile the maker manifest to its separately verified tier inputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("--pairs", type=int, required=True)
    args = parser.parse_args()
    maker_path = args.source / "verified-manifest.csv"
    tiers_path = args.source / "verified-tiers.csv"
    with maker_path.open(encoding="utf8") as file:
        maker = list(csv.DictReader(file))
    with tiers_path.open(encoding="utf8") as file:
        tiers = list(csv.DictReader(file))
    levels = (
        "sample", "chunk", "expected", "reference", "miniaod", "aod", "rebuilt",
        "event_id_sha256", "gen_momenta_sha256", "reference_bytes", "reference_adler32",
    )
    assert len(maker) == len(tiers) == args.pairs
    for rows in (maker, tiers):
        assert len({row["tag"] for row in rows}) == args.pairs
    by_tag = {row["tag"]: row for row in tiers}
    for row in maker:
        original = by_tag[row["tag"]]
        assert all(row[key] == original[key] for key in levels), row["tag"]
        assert re.fullmatch(r"(2Mu2E|4Mu)_\d+GeV_\d+p\d+GeV_\d+p\d+mm", row["sample"]), row
        assert re.fullmatch(r"s\d{3}", row["chunk"]), row
        assert row["tag"] == f'{row["sample"]}_{row["chunk"]}'
        assert "/miniaod_study/2024/" in row["reference"], row
        assert "/nano/" in row["rebuilt"], row
        assert int(row["expected"]) == int(row["maker_read"]) == int(row["maker_written"]) == 200, row
        assert int(row["reference_bytes"]) > 0 and int(row["rebuilt_bytes"]) > 0, row
        for key in ("reference_adler32", "rebuilt_adler32"):
            assert re.fullmatch(r"[a-fA-F0-9]{8}", row[key]), row
        for key in ("event_id_sha256", "gen_momenta_sha256"):
            assert re.fullmatch(r"[a-fA-F0-9]{64}", row[key]), row
    assert len({row["gen_momenta_sha256"] for row in maker}) == len(maker)
    shutil.copy2(maker_path, args.target)
    print(f"Accepted all {len(maker)} verified MiniAOD-made/reference pairs and {sum(int(r['expected']) for r in maker)} events.")


if __name__ == "__main__":
    main()
