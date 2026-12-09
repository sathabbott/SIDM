# -----------------------------------------------------------------------------
# tables.py
# Read and write the original-point comparison tables.
# -----------------------------------------------------------------------------
import csv


def read(path):
    """Load rows with their original column names."""
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def write(path, rows, fields=None):
    """Save rows or an empty receipt with explicitly supplied field names."""
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
