"""Exercise the native engine with an artificial two-sided donor and paired policies."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    binary = Path(sys.argv[1]).resolve(strict=True)
    fixture = Path(__file__).resolve().parents[1]/"examples/market"
    with tempfile.TemporaryDirectory() as shared:
        first, second = (Path(shared)/name for name in ("first", "second"))
        for out in (first, second):
            out.mkdir()
            subprocess.run([binary, fixture, fixture, fixture/"policies.tsv", out,
                            fixture/"backup.tsv"], check=True, capture_output=True)
        for filename in ("donors.csv", "transplants.csv", "waitlist.csv", "rescue_donors.csv"):
            assert (first/filename).read_bytes() == (second/filename).read_bytes(), filename
        donors = rows(first/"donors.csv")
        assert {row["scenario"] for row in donors} == {"reference", "kdpi_routed"}
        assert len(donors) == 2
        assert all(int(r["recovered"]) == int(r["transplanted"]) == 2
                   and int(r["expired"]) == int(r["in_progress"]) == 0 for r in donors)
        placements = rows(first/"transplants.csv")
        assert len(placements) == 4
        assert len({(r["scenario"], r["person"]) for r in placements}) == 4
        for r in rows(first/"rescue_donors.csv"):
            assert 0 < int(r["started_contacts"]) <= int(r["queued_contacts"]) <= int(r["contact_budget"])
    print("Synthetic smoke test passed: deterministic ledgers, inventory, and review budget.")


if __name__ == "__main__":
    main()
