"""Exercise the native engine with an artificial two-sided donor and paired policies."""
import csv
from pathlib import Path
import resource
import signal
import subprocess
import sys
import tempfile


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def run(binary, fixture, policies, out, **kwargs):
    out.mkdir()
    return subprocess.run([binary, fixture, fixture, policies, out, fixture/"backup.tsv"],
                          capture_output=True, text=True, **kwargs)


def limit_output_file_size():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (1024, 1024))


def main():
    binary = Path(sys.argv[1]).resolve(strict=True)
    fixture = Path(__file__).resolve().parents[1]/"examples/market"
    with tempfile.TemporaryDirectory() as shared:
        work = Path(shared)
        first, second = work/"first", work/"second"
        policies = fixture/"policies.tsv"
        for out in (first, second):
            result = run(binary, fixture, policies, out)
            assert result.returncode == 0, result.stderr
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

        reference_row = policies.read_text().splitlines()[0]
        bad_policies = work/"invalid_policies.tsv"
        for name, row, diagnostic in (
            ("duplicate", reference_row, "Duplicate scenario name: reference"),
            ("comma", reference_row.replace("reference", "ref,erence", 1), "Scenario name cannot contain"),
            ("quote", reference_row.replace("reference", '\"reference\"', 1), "Scenario name cannot contain"),
            ("malformed", "incomplete 1", "Malformed future policy row"),
        ):
            bad_policies.write_text(reference_row + "\n" + row + "\n")
            out = work/name
            result = run(binary, fixture, bad_policies, out)
            assert result.returncode == 1 and diagnostic in result.stderr, result
            assert not any(out.iterdir()), "Invalid policies must fail before writing results"

        result = run(binary, fixture, policies, work/"limited", preexec_fn=limit_output_file_size)
        assert result.returncode == 1 and "Could not finish writing output file" in result.stderr, result
        assert "donors.csv" in result.stderr, result.stderr
        assert "events scheduled" not in result.stdout, result.stdout
    print("Synthetic smoke test passed: deterministic ledgers, inventory, review budget, and error handling.")


if __name__ == "__main__":
    main()
