"""Exercise the native engine with an artificial two-sided donor and paired policies."""
import csv
from itertools import product
from pathlib import Path
import resource
from shutil import copytree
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


def check_long_schedule(binary, fixture, work, placements):
    day = 86400
    schedule = work/"long_schedule"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text(f"{1825*day}\t0\t4\n")
    recipient = next(row for row in placements if row["scenario"] == "reference" and row["person"] != "0")
    prior = int(recipient["listing"])
    registry = schedule/"listings.tsv"
    listings = registry.read_text().splitlines()
    person, profile, _ = listings[prior].split()
    registry.write_text("\n".join([*listings, f"{person}\t{profile}\t1"]) + "\n")
    plan = schedule/"kidney_returns.tsv"
    delay = 1000*day
    plan.write_text(f"{prior}\t{len(listings)}\t1\t{delay}\t{delay}\t-1\t-1\n")
    output = work/"long"
    result = run(binary, schedule, schedule/"policies.tsv", output)
    assert result.returncode == 0, result.stderr
    returned = [row for row in rows(output/"kidney_returns.csv")
                if row["scenario"] == "reference" and row["event"] == "returned"]
    assert len(returned) == 1 and returned[0]["person"] == person
    assert int(returned[0]["second"]) == int(recipient["absolute_second"]) + delay

    plan.write_text(f"{prior}\t{len(listings)}\t1\t{1825*day+1}\t-1\t-1\t-1\n")
    result = run(binary, schedule, schedule/"policies.tsv", work/"invalid_long")
    assert result.returncode == 1 and "Invalid or duplicate kidney waiting-list return" in result.stderr, result


def check_repeat_matching_record(binary, fixture, work):
    schedule = work/"repeat_schedule"
    copytree(fixture, schedule)
    (schedule/"antigens.bin").write_bytes(bytes([1,0,1,1,1]))
    (schedule/"arrivals.tsv").write_text("0\t100\t160\n0\t5400\t5460\n0\t6000\t6060\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n1\t1\n2\t1\n")
    (schedule/"opening_cpra.tsv").write_text("1\t0.63\n")
    listings = schedule/"listings.tsv"
    with listings.open("a") as stream:
        stream.write("1\t1\t1\n1\t1\t1\n")
    (schedule/"kidney_returns.tsv").write_text("1\t5\t1\t60\t-1\t-1\t-1\t32\n5\t6\t1\t60\t-1\t-1\t-1\t32\n")
    output = work/"repeat_transplants"
    result = run(binary, schedule, schedule/"policies.tsv", output)
    assert result.returncode == 0, result.stderr
    placements = [row for row in rows(output/"transplants.csv") if row["scenario"] == "reference"]
    assert [(row["person"], float(row["cpra"])) for row in placements] == [("1", .63)]*3, placements
    ages = [float(row["age_at_listing"]) for row in placements]
    assert ages[0] < ages[1] < ages[2], ages


def check_arrival_typing(binary, fixture, work, placements):
    schedule = work/"typing_schedule"
    copytree(fixture, schedule)
    excluded = next(row for row in placements if row["scenario"] == "reference")
    listing = (schedule/"listings.tsv").read_text().splitlines()[int(excluded["listing"])]
    profile = int(listing.split()[1])
    antigens = schedule/"antigens.bin"
    original = antigens.read_bytes()
    override = bytearray(original)
    override[profile] |= 1
    antigens.write_bytes(original + override)
    donor_table = schedule/"donors.tsv"
    donor = donor_table.read_text().split()
    alternative = donor.copy()
    alternative[3] = "15"
    original_donor = "\t".join(donor) + "\n"
    donor_table.write_text(original_donor + "\t".join(alternative) + "\n")
    typing = schedule/"arrival_donor_typing.tsv"
    typing.write_text("0\t1\n")
    output = work/"typed_donor"
    result = run(binary, schedule, schedule/"policies.tsv", output)
    assert result.returncode == 0, result.stderr
    actual = [row for row in rows(output/"transplants.csv") if row["scenario"] == "reference"]
    assert actual and all(row["person"] != excluded["person"] for row in actual), actual
    assert all(row["recovered"] == "2" for row in rows(output/"donors.csv"))
    assert {row["kdpi"] for row in actual} == {excluded["kdpi"]}, actual

    alternative[2] = "4"
    donor_table.write_text(original_donor + "\t".join(alternative) + "\n")
    result = run(binary, schedule, schedule/"policies.tsv", work/"typing_wrong_blood_type")
    assert result.returncode == 1 and "Invalid generated donor typing" in result.stderr, result


def check_dual_transport(binary, fixture, work, policies):
    schedule = work/"dual_transport_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("10000\t-1\t4\n")
    (schedule/"arrivals.tsv").write_text("0\t-60\t-20\n")
    (schedule/"active_allocations.tsv").write_text("1\n")
    (schedule/"snapshot_activity.tsv").write_text("0\t1\n1\t1\n3\t1\n")
    (schedule/"paired_kidney_acceptance.tsv").write_text("0\n")
    (schedule/"post_acceptance_clock.tsv").write_text("".join(
        f"{band}\t{phase}\t20\t50\n" for band in range(4) for phase in range(4) for _ in range(128)))
    active = schedule/"active_0"
    active.mkdir()
    (active/"allocation.tsv").write_text("-1\t-1\t3\t0\t-1\t700\t0\t0\t0\t-1\t0\t0\n")
    (active/"index_ranks.tsv").write_text("0\t0\t1\t1\n1\t0\t1\n")
    (active/"index_open_kidney_locations.tsv").write_text("0\t0\t-10\n1\t1\t180\n")

    ordinary, cancelled = work/"dual_transport", work/"cancel_dual_transport"
    result = run(binary, schedule, policies, ordinary)
    assert result.returncode == 0, result.stderr
    placement, = rows(ordinary/"transplants.csv")
    assert (placement["person"], placement["side"], placement["hospital_check_in_second"],
            placement["absolute_second"]) == ("0", "both", "200", "250"), placement

    (schedule/"kidney_test_releases.tsv").write_text("0\t190\t0\t3\t0\t717\n")
    (schedule/"first_kidney_side.tsv").write_text("program\t0\nopo\t0\n")
    result = run(binary, schedule, policies, cancelled)
    assert result.returncode == 0, result.stderr
    placement, = rows(cancelled/"transplants.csv")
    assert (placement["person"], placement["side"], placement["hospital_check_in_second"]) == (
        "1", "right", "220"), placement


def check_priority_notice(binary, fixture, work, policies):
    schedule = work/"priority_notice_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("10000\t0\t4\n")
    donors = schedule/"donors.tsv"
    profile = donors.read_text().split()
    profile[1] = "1"
    donors.write_text("\t".join(profile) + "\n")
    (schedule/"arrivals.tsv").write_text("0\t-60\t-20\n")
    (schedule/"active_allocations.tsv").write_text("1\n")
    (schedule/"snapshot_activity.tsv").write_text("0\t1\n1\t1\n3\t1\n")
    active = schedule/"active_0"
    active.mkdir()
    (active/"index_ranks.tsv").write_text("0\t0\t0\n1\t0\t1\n")
    policy = schedule/"policies.tsv"
    fields = policies.read_text().split()
    fields[7] = "1"
    policy.write_text("\t".join(fields) + "\n")

    for mode in ("priority_notice_window.tsv", "priority_single_notice.tsv", "priority_anchored_notice.tsv"):
        window = schedule/mode
        window.write_text("0 100 0\n")
        for next_notice in (-1, 30):
            (active/"allocation.tsv").write_text(f"-1\t-1\t1\t0\t-1\t700\t0\t0\t0\t{next_notice}\t0\t0\n")
            output = work/f"{mode}_{next_notice}"
            result = run(binary, schedule, policy, output)
            assert result.returncode == 0, result.stderr
            notices = [row["time"] for row in rows(output/"focal_events.csv") if row["event"] == "electronic_notice"]
            assert notices == [str(max(0, next_notice))], notices
            placement, = rows(output/"transplants.csv")
            assert (placement["person"], placement["matched_rank"]) == ("0", "1"), placement
        window.unlink()


def check_single_priority_notice(binary, fixture, work, policies):
    schedule = work/"single_priority_input"
    copytree(fixture, schedule)
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    decisions = schedule/"decisions.tsv"
    initial = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join("\t".join([*row,"1",".0001"])+"\n" for row in initial))
    design = list(product(range(2),range(3),range(128)))
    for name, values in (("outreach_waves.tsv",(1,180)),("outreach_ranges.tsv",(1,1,1))):
        (schedule/name).write_text("".join("\t".join(map(str,(*cell,*values)))+"\n" for cell in design))
    (schedule/"trace_initial_responses").touch()
    (schedule/"trace_final_responses").touch()
    policy = schedule/"policies.tsv"
    fields = policies.read_text().split()
    fields[9:11] = ["1000", "1000"]
    policy.write_text("\t".join(fields)+"\n")

    window = schedule/"priority_single_notice.tsv"
    for trial, configuration, expected in (
        ("control", None, [(100, 1), (280, 2), (460, 3)]),
        ("window_start", "15 40 40\n", [(100, 1), (175, 2), (280, 3)]),
        ("notice_spacing", "0 40 90\n", [(100, 1), (190, 2), (280, 3)]),
        ("outside_window", "0 30 90\n", [(100, 1), (280, 2), (460, 3)]),
        ("repeated_spacing", "0 130 75\n", [(100, 1), (175, 2), (250, 3)]),
    ):
        if configuration is not None:
            window.write_text(configuration)
        output = work/f"single_priority_{trial}"
        result = run(binary,schedule,policy,output)
        assert result.returncode == 0, result.stderr
        initial_events = rows(output/"initial_responses.csv")
        notices = [(int(row["second"]), int(row["rank"])) for row in initial_events if row["event"] == "notice"]
        assert notices == expected, (trial, notices)
        accelerated = [row for row in initial_events if row["event"] == "priority_single_notice"]
        assert [(int(row["second"]), int(row["rank"])) for row in accelerated] == [
            (at,rank) for at,rank in expected if rank>1 and at<280], (trial, accelerated)
        primary = [int(row["rank"]) for row in rows(output/"final_responses.csv") if row["event"] == "primary"]
        assert primary == [1,2,3], (trial, primary)
        donor, = rows(output/"donors.csv")
        assert int(donor["notice_waves"]) == len(notices) - len(accelerated), donor

    (schedule/"priority_notice_window.tsv").write_text("0 30 0\n")
    result = run(binary,schedule,policy,work/"incompatible_priority_modes")
    assert result.returncode == 1 and "Choose one priority notice mode" in result.stderr, result

    window.unlink()
    (schedule/"priority_notice_window.tsv").unlink()
    (schedule/"arrival_information_ready.tsv").write_text("0 100\n")
    (schedule/"priority_anchored_notice.tsv").write_text("-120 -30 25\n")
    output = work/"anchored_priority_wave"
    result = run(binary,schedule,policy,output)
    assert result.returncode == 0, result.stderr
    notices = [(int(row["second"]), int(row["rank"])) for row in rows(output/"initial_responses.csv")
               if row["event"] == "notice"]
    assert notices == [(100,1),(125,2),(460,3)], notices
    donor, = rows(output/"donors.csv")
    assert donor["notice_waves"] == "3", donor

    (schedule/"priority_anchored_notice.tsv").unlink()
    (schedule/"arrival_information_ready.tsv").unlink()
    fields[7] = "1"
    policy.write_text("\t".join(fields) + "\n")
    for gap in (5, 180):
        (schedule/"outreach_waves.tsv").write_text("".join(
            "\t".join(map(str, (*cell, 1, gap))) + "\n" for cell in design))
        output = work/f"notice_after_refusal_{gap}"
        result = run(binary, schedule, policy, output)
        assert result.returncode == 0, result.stderr
        refusal, = [int(row["second"]) for row in rows(output/"final_responses.csv")
                    if row["event"] == "program_no" and row["rank"] == "1"]
        notice, = [int(row["second"]) for row in rows(output/"initial_responses.csv")
                   if row["event"] == "notice" and row["rank"] == "2"]
        assert notice == (refusal if gap == 5 else 280), (gap, refusal, notice)

    gap_table = schedule/"outreach_clamp_gaps.tsv"
    gap_table.write_text("".join("\t".join(map(str, (*cell, 120, 60))) + "\n" for cell in design))
    for clamp, expected in ((101, 220), (100, 160)):
        (schedule/"arrivals.tsv").write_text(f"0\t100\t{clamp}\n")
        output = work/f"clamp_notice_gap_{clamp}"
        result = run(binary, schedule, policy, output)
        assert result.returncode == 0, result.stderr
        notice, = [int(row["second"]) for row in rows(output/"initial_responses.csv")
                   if row["event"] == "notice" and row["rank"] == "2"]
        assert notice == expected, (clamp, notice)
    gap_table.write_text("0\t0\t0\t120\t0\n")
    result = run(binary, schedule, policy, work/"invalid_clamp_notice_gap")
    assert result.returncode == 1 and "Malformed clamp-aware outreach gaps" in result.stderr, result

    gap_table.unlink()
    (schedule/"arrivals.tsv").write_text("0\t100\t160\n")
    (schedule/"trace_clamp_pending_notice").touch()
    residual_table = schedule/"outreach_clamp_residual.tsv"
    for delay, expected in ((0, 160), (50, 210), (190, 350)):
        residual_table.write_text("".join(f"{dcd}\t{sample}\t{delay}\n"
                                         for dcd, sample in product(range(2), range(128))))
        output = work/f"notice_revised_at_clamp_{delay}"
        result = run(binary, schedule, policy, output)
        assert result.returncode == 0, result.stderr
        notice, = [int(row["second"]) for row in rows(output/"initial_responses.csv")
                   if row["event"] == "notice" and row["rank"] == "2"]
        record, = rows(output/"clamp_pending_notice.csv")
        assert notice == expected, (delay, notice)
        assert (record["pending"], int(record["planned_notice"]), int(record["revised_notice"])) == (
            "1", 280, expected), record


def check_original_list_closure(binary, fixture, work, policies):
    schedule = work/"closure_input"
    copytree(fixture, schedule)
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"range_and_release.tsv").write_text("0 0\n")
    (schedule/"trace_initial_responses").touch()
    (schedule/"trace_final_responses").touch()
    design = list(product(range(2),range(3),range(128)))
    for name, values in (("outreach_waves.tsv",(1,180)),("outreach_ranges.tsv",(1,1,1))):
        (schedule/name).write_text("".join("\t".join(map(str,(*cell,*values)))+"\n" for cell in design))
    decisions = schedule/"decisions.tsv"
    inputs = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join("\t".join([*row,"1","1"])+"\n" for row in inputs))

    control = work/"closure_control"
    result = run(binary,schedule,policies,control)
    assert result.returncode == 0, result.stderr
    (schedule/"trace_original_list_closure").touch()
    traced = work/"closure_trace"
    result = run(binary,schedule,policies,traced)
    assert result.returncode == 0, result.stderr
    for name in ("donors.csv","transplants.csv","waitlist.csv","initial_responses.csv","final_responses.csv"):
        assert (traced/name).read_bytes() == (control/name).read_bytes(), name
    statuses = {row["state"]: row for row in rows(traced/"original_list_closure.csv")}
    assert len(statuses) == 7 and all(row["placed_sides"] == "1" for row in statuses.values()), statuses
    assert sum(int(row["entries"]) for row in statuses.values()) == 3, statuses
    assert (statuses["unnotified"]["entries"],statuses["unnotified"]["deepest_rank"]) == ("2","3"), statuses
    assert statuses["placed"]["deepest_rank"] == "1", statuses
    replies = rows(traced/"final_responses.csv")
    assert {row["rank"] for row in replies} == {"1"}, replies


def check_grouped_initial_replies(binary, fixture, work, policies):
    schedule = work/"grouped_initial_input"
    copytree(fixture, schedule)
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"range_and_release.tsv").write_text("0 0\n")
    (schedule/"reply_seconds.tsv").write_text("".join(f"{position+2}\t{position+2}\n" for position in range(128)))
    candidates = schedule/"candidates.tsv"
    profiles = [line.split() for line in candidates.read_text().splitlines()]
    for profile in profiles:
        profile[1] = profiles[0][1]
    candidates.write_text("".join("\t".join(row)+"\n" for row in profiles))
    (schedule/"trace_initial_responses").touch()
    decisions = schedule/"decisions.tsv"
    bands = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    clock = schedule/"group_initial_reply_clock"
    interest = schedule/"group_initial_interest_draw"

    def replies(trial, seed, probability):
        decisions.write_text("".join("\t".join([*row,str(probability),".0001"])+"\n" for row in bands))
        (schedule/"run.tsv").write_text(f"10000\t0\t{seed}\n")
        output = work/trial
        result = run(binary,schedule,policies,output)
        assert result.returncode == 0, result.stderr
        reply = [row for row in rows(output/"initial_responses.csv") if row["event"] in {"yes","no"}]
        assert sorted(int(row["rank"]) for row in reply) == [1,2,3], (trial, reply)
        return reply

    control = replies("initial_clock_control", 4, 1)
    assert len({row["second"] for row in control}) > 1, control
    (schedule/"trace_initial_contacts").touch()
    (schedule/"trace_ordinary_queue").touch()
    traced = replies("initial_contact_trace", 4, 1)
    assert control == traced
    contacts = rows(work/"initial_contact_trace"/"initial_contacts.csv")
    assert all(row["contact_size"] == "3" for row in contacts), contacts
    started, = [row for row in contacts if row["event"] == "review_started"]
    notices = [row for row in contacts if row["event"] == "notice"]
    assert len(notices) == 3 and all(row["contact"] == started["contact"] for row in notices), contacts
    waits = rows(work/"initial_contact_trace"/"ordinary_queue.csv")
    blocked = [row["rank"] for row in waits if row["reason"] == "initial_response"]
    assert blocked and set(blocked) <= {"1","2","3"}, waits

    clock.touch()
    shared = replies("initial_clock_shared", 4, 1)
    first_time, = {row["second"] for row in control if row["rank"] == "1"}
    assert {row["second"] for row in shared} == {first_time}, shared
    clock.unlink()

    observed = set()
    for seed in range(4,12):
        interest.unlink(missing_ok=True)
        original = replies(f"initial_draw_control_{seed}", seed, .5)
        observed.add(len({row["event"] for row in original}))
        interest.touch()
        dependent = replies(f"initial_draw_shared_{seed}", seed, .5)
        assert len({row["event"] for row in dependent}) == 1, dependent
    assert 2 in observed, observed


def check_transport_clock_order(binary, fixture, work, policies):
    schedule = work/"transport_clock_input"
    copytree(fixture, schedule)
    hour = 3600
    (schedule/"run.tsv").write_text(f"{12*hour}\t0\t4\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    delays = [(6*hour,2*hour)] + [(hour,hour)]*3
    (schedule/"post_acceptance_clock.tsv").write_text("".join(
        f"{band}\t{phase}\t{check_in}\t{preparation}\n"
        for band in range(4) for phase,(check_in,preparation) in enumerate(delays) for _ in range(128)))
    policy = work/"transport_clock_policy.tsv"
    settings = policies.read_text().split()
    settings[8] = "120"
    policy.write_text("\t".join(settings)+"\n")

    def placement(name, arrival, clamp):
        (schedule/"arrivals.tsv").write_text(f"0\t{arrival}\t{clamp}\n")
        output = work/name
        result = run(binary, schedule, policy, output)
        assert result.returncode == 0, result.stderr
        transplant, = rows(output/"transplants.csv")
        return transplant

    clamp = int(placement("clock_probe",100,160)["patient_acceptance_second"])
    first = placement("at_clamp",100,clamp)
    later = placement("one_second_after_clamp",101,clamp)
    assert first["person"] == later["person"]
    assert int(first["patient_acceptance_second"]) == clamp
    assert int(later["patient_acceptance_second"]) == clamp+1
    for row in (first,later):
        assert int(row["hospital_check_in_second"]) == clamp+6*hour, row
        assert int(row["absolute_second"]) == clamp+8*hour, row


def check_arrival_transport_origin(binary, fixture, work, policies):
    schedule = work/"transport_origin_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    clock = schedule/"post_acceptance_clock.tsv"
    clock.write_text("".join(
        f"{band}\t{phase}\t{100*(band+1)}\t50\n"
        for band in range(4) for phase in range(4) for _ in range(128)))
    origin_input = schedule/"arrival_kidney_transport_origins.tsv"

    def measure(name):
        output = work/name
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        operation, = rows(output/"transplants.csv")
        trip, = rows(output/"kidney_transport.csv")
        assert (trip["listing"], trip["side"], trip["surgery"], trip["check_in"]) == (
            operation["listing"], operation["side"], operation["absolute_second"], operation["hospital_check_in_second"])
        return operation, trip

    original = work/"transport_origin_untraced"
    result = run(binary, schedule, policies, original)
    assert result.returncode == 0, result.stderr
    assert not (original/"kidney_transport.csv").exists()
    (schedule/"trace_kidney_transport").touch()
    archive_operation, archive = measure("transport_origin_archive")
    assert [archive_operation] == rows(original/"transplants.csv")
    assert (archive["origin"], archive["transport_distance_nm"]) == ("archive", "0"), archive

    origin_input.write_text("0\t90\t0\n")
    supplied_operation, supplied = measure("transport_origin_supplied")
    assert supplied["origin"] == "supplied" and int(supplied["transport_distance_nm"]) > 500, supplied
    for field in ("listing", "matched_rank", "distance_nm", "patient_acceptance_second"):
        assert archive_operation[field] == supplied_operation[field], (archive_operation, supplied_operation)
    assert archive["departure"] == supplied["departure"], (archive, supplied)
    assert int(archive["check_in"]) - int(archive["departure"]) == 100, archive
    assert int(supplied["check_in"]) - int(supplied["departure"]) == 400, supplied

    for name, values in (("duplicate", "0 90 0\n0 0 0\n"), ("invalid", "0 0 91\n")):
        origin_input.write_text(values)
        result = run(binary, schedule, policies, work/f"transport_origin_{name}")
        assert result.returncode == 1 and "Invalid generated donor kidney transport origin" in result.stderr, result
    origin_input.write_text("0\t90\t0\n")
    clock.unlink()
    result = run(binary, schedule, policies, work/"transport_origin_no_clock")
    assert result.returncode == 1 and "require staged kidney transport" in result.stderr, result


def check_completed_final_check(binary, fixture, work, policies):
    schedule = work/"completed_check_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("10000\t-1\t4\n")
    (schedule/"arrivals.tsv").write_text("0\t-60\t-20\n")
    (schedule/"active_allocations.tsv").write_text("1\n")
    (schedule/"snapshot_activity.tsv").write_text("0\t1\n1\t1\n3\t1\n")
    (schedule/"post_acceptance_clock.tsv").write_text("".join(
        f"{band}\t{phase}\t20\t50\n" for band in range(4) for phase in range(4) for _ in range(128)))
    active = schedule/"active_0"
    active.mkdir()
    (active/"allocation.tsv").write_text("-1\t-1\t0\t0\t-1\t700\t2\t1\t0\t-1\t0\t0\n")
    (active/"index_ranks.tsv").write_text("0\t0\t4\n")
    (active/"index_held.tsv").write_text("0\t0\t-5\n")
    transport = active/"index_held_transport.tsv"
    transport.write_text("0\t-45\t-18\t-10\t220\t1\n")

    output = work/"completed_check"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    placement, = rows(output/"transplants.csv")
    assert (placement["patient_acceptance_second"], placement["hospital_check_in_second"],
            placement["final_check_second"], placement["absolute_second"]) == ("-45", "-10", "-5", "220"), placement

    cutoffs = schedule/"trace_kidney_inventory.tsv"
    cutoffs.write_text("0\n219\n220\n")
    snapshot = work/"completed_check_inventory"
    result = run(binary, schedule, policies, snapshot)
    assert result.returncode == 0, result.stderr
    opening = {row["second"]: row for row in rows(snapshot/"kidney_inventory.csv") if row["cohort"] == "opening"}
    assert [opening[t]["awaiting_surgery"] for t in ("0", "219", "220")] == ["1", "1", "0"], opening
    assert opening["220"]["transplanted"] == "1", opening
    for name in ("donors.csv", "transplants.csv", "waitlist.csv"):
        assert (snapshot/name).read_bytes() == (output/name).read_bytes(), name
    cutoffs.write_text("0\n80\n165\n220\n")
    (active/"index_held.tsv").write_text("0\t0\t165\n")
    transport.write_text("0\t-45\t-18\t80\t220\t1\n")
    snapshot = work/"transport_inventory"
    result = run(binary, schedule, policies, snapshot)
    assert result.returncode == 0, result.stderr
    opening = {row["second"]: row for row in rows(snapshot/"kidney_inventory.csv") if row["cohort"] == "opening"}
    assert opening["0"]["in_transit"] == "1", opening
    assert opening["80"]["awaiting_final_checks"] == "1", opening
    assert opening["165"]["awaiting_surgery"] == "1", opening
    assert opening["220"]["transplanted"] == "1", opening
    (active/"index_held.tsv").write_text("0\t0\t-5\n")

    for label, surgery, outcome in (("failed", 220, 0), ("unknown", 220, -1), ("past_surgery", -2, 1)):
        transport.write_text(f"0\t-45\t-18\t-10\t{surgery}\t{outcome}\n")
        result = run(binary, schedule, policies, work/f"completed_check_{label}")
        assert result.returncode == 1, result
        assert "Held kidney transport" in result.stderr or "past held-kidney check" in result.stderr, result


def check_primary_program_teams(binary, fixture, work, policies):
    schedule = work/"primary_teams_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("800\t1\t4\n")
    (schedule/"arrivals.tsv").write_text("0\t-60\t120\n0\t-50\t18\n")
    donors = schedule/"donors.tsv"
    profile = donors.read_text().split()
    profile[1] = "1"
    donors.write_text("\t".join(profile)+"\n")
    (schedule/"active_allocations.tsv").write_text("2\n")
    (schedule/"snapshot_activity.tsv").write_text("0\t1\n1\t1\n3\t1\n")
    (schedule/"clinical_responses.tsv").write_text("0\t-1\t-1\t-1\t12\t1\t1\n1\t-1\t-1\t-1\t8\t1\t1\n")
    (schedule/"trace_primary_program_work").touch()
    candidates = schedule/"candidates.tsv"
    lines = [line.split("\t") for line in candidates.read_text().splitlines()]
    lines[1][1] = lines[3][1] = lines[0][1]
    candidates.write_text("".join("\t".join(line)+"\n" for line in lines))

    active = [schedule/"active_0", schedule/"active_1"]
    for folder in active:
        folder.mkdir()
    (active[0]/"allocation.tsv").write_text("0\t0\t1\t0\t50\t700\t0\t1\t0\t-1\t1\t0\n")
    (active[0]/"index_ranks.tsv").write_text("0\t0\t1\n")
    (active[1]/"index_ranks.tsv").write_text("1\t0\t1\n")

    settings = (("independent", None, 700, ["12"]),
                ("one_team", 1, 700, ["24"]),
                ("queued_timeout", 1, 18, []))
    for name, capacity, stop, expected in settings:
        (active[1]/"allocation.tsv").write_text(f"-1\t-1\t1\t0\t-1\t{stop}\t0\t0\t0\t-1\t0\t0\n")
        if capacity is not None:
            (schedule/"primary_program_teams.tsv").write_text(f"{capacity}\n")
        output = work/f"primary_teams_{name}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        calls = [row["time"] for row in rows(output/"focal_events.csv")
                 if row["donor"] == "1" and row["event"] == "patient_called"]
        assert calls == expected, calls
        review, = [row for row in rows(output/"primary_program_work.csv") if row["donor"] == "1"]
        started = "0" if capacity is None else "12"
        assert (review["offer_opened"], review["queued"], review["review_started"], review["program_ended"]) == (
            "0", "0", started, expected[0] if expected else str(stop)), review
        if stop == 18:
            other, = [row for row in rows(output/"donors.csv") if row["donor"]=="1"]
            assert other["primary_timeouts"] == "1", other


    (schedule/"arrivals.tsv").write_text("0\t-60\t120\n0\t-50\t18\n0\t-70\t15\n")
    (schedule/"active_allocations.tsv").write_text("3\n")
    older = schedule/"active_2"
    older.mkdir()
    (older/"allocation.tsv").write_text("3\t0\t1\t0\t700\t700\t0\t1\t0\t-1\t3\t10\n")
    (older/"index_ranks.tsv").write_text("3\t0\t1\n")
    for name, deadline, expected in (("queued_at_opening", 700, ["36"]), ("opening_deadline", 20, [])):
        (active[1]/"allocation.tsv").write_text(f"1\t0\t1\t0\t{deadline}\t700\t0\t1\t0\t-1\t3\t5\n")
        output = work/f"primary_teams_{name}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        calls = [row["time"] for row in rows(output/"focal_events.csv")
                 if row["donor"] == "1" and row["event"] == "patient_called"]
        assert calls == expected, calls
        if not expected:
            younger, = [row for row in rows(output/"donors.csv") if row["donor"] == "1"]
            assert younger["primary_timeouts"] == "1", younger
            review, = [row for row in rows(output/"primary_program_work.csv") if row["donor"] == "1"]
            assert (review["review_started"], review["program_ended"], review["outcome"]) == (
                "-1", str(deadline), "program_deadline"), review
    (schedule/"primary_program_teams.tsv").unlink()
    result = run(binary, schedule, policies, work/"opening_queue_without_capacity")
    assert result.returncode == 1 and "requires primary program teams" in result.stderr, result

    shared = schedule/"shared_program_teams"
    shared.touch()
    result = run(binary, schedule, policies, work/"shared_without_capacity")
    assert result.returncode == 1 and "Shared program teams require primary program teams" in result.stderr, result

    (schedule/"primary_program_teams.tsv").write_text("1\n")
    (schedule/"active_allocations.tsv").write_text("2\n")
    (schedule/"arrivals.tsv").write_text("0\t-60\t120\n0\t-50\t18\n0\t1\t60\n")
    (active[1]/"allocation.tsv").write_text("-1\t-1\t1\t0\t-1\t700\t0\t0\t5\t-1\t0\t0\n")
    (schedule/"trace_initial_contacts").touch()
    output = work/"shared_primary_delays_intake"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    contact = [row for row in rows(output/"initial_contacts.csv") if row["donor"] == "2" and row["center"] == "0"]
    sent = [int(row["second"]) for row in contact if row["event"] == "notice"]
    served = [int(row["second"]) for row in contact if row["event"] == "review_started"]
    review, = [row for row in rows(output/"primary_program_work.csv") if row["donor"] == "1"]
    assert (review["offer_opened"], review["review_started"]) == ("5", "12"), review
    assert sent and min(sent) < 5 and served and min(served) == 24, contact

    (schedule/"arrivals.tsv").write_text("0\t-60\t120\n0\t-50\t18\n")
    (schedule/"occupied_teams.tsv").write_text("0\t30\n")
    for stop, started in ((700, "30"), (20, "-1")):
        (active[1]/"allocation.tsv").write_text(f"-1\t-1\t1\t0\t-1\t{stop}\t0\t0\t0\t-1\t0\t0\n")
        output = work/f"shared_intake_delays_primary_{stop}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        review, = [row for row in rows(output/"primary_program_work.csv") if row["donor"] == "1"]
        assert (review["review_started"], review["deadline"]) == (started, str(stop)), review

def check_primary_clamp_odds(binary, fixture, work, policies):
    schedule = work/"primary_clamp_input"
    copytree(fixture, schedule)
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join(
        "\t".join([*line.split()[:-1], "0.5"]) + "\n" for line in decisions.read_text().splitlines()))
    early_policy = work/"pre_clamp_policy.tsv"
    policy = policies.read_text().split()
    policy[8] = "100"
    early_policy.write_text("\t".join(policy) + "\n")
    odds = schedule/"primary_clamp_odds.tsv"
    odds.write_text("-1\t1e8\n0\t1e-8\n5\t1e8\n")

    def observe(name, clamp):
        (schedule/"arrivals.tsv").write_text(f"0\t100\t{clamp}\n")
        output = work/name
        result = run(binary, schedule, early_policy, output)
        assert result.returncode == 0, result.stderr
        return [(int(row["time"]), row["event"]) for row in rows(output/"focal_events.csv")
                if row["event"] in ("patient_called", "program_declined_primary")]

    (reply, event), = observe("clamp_before", 160)
    assert event == "patient_called"
    assert observe("clamp_exact", reply) == [(reply, "program_declined_primary")]
    assert observe("clamp_four_seconds", reply-4) == [(reply, "program_declined_primary")]
    assert observe("clamp_five_seconds", reply-5) == [(reply, "patient_called")]
    odds.write_text("0\t1\n5\t0.5\n")
    result = run(binary, schedule, early_policy, work/"clamp_missing_before")
    assert result.returncode == 1 and "primary clamp odds" in result.stderr, result


def check_information_and_review_start(binary, fixture, work, policies):
    schedule = work/"information_ready_input"
    copytree(fixture, schedule)
    readiness = schedule/"arrival_information_ready.tsv"
    readiness.write_text("0\t150\n")
    (schedule/"primary_review_start_delay.tsv").write_text("28\n")
    (schedule/"trace_primary_program_starts").touch()
    output = work/"information_ready"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    donor, = rows(output/"donors.csv")
    assert donor["info_ready"] == donor["first_primary_at"] == "150", donor
    first, *_ = rows(output/"primary_program_starts.csv")
    assert (first["offer_opened"], first["review_started"]) == ("150", "178"), first

    readiness.write_text("0\t99\n")
    invalid = run(binary, schedule, policies, work/"invalid_information_ready")
    assert invalid.returncode == 1 and "Invalid donor information-ready time" in invalid.stderr, invalid


def check_donor_commitment_ready(binary, fixture, work, policies):
    schedule = work/"commitment_ready_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"trace_final_responses").touch()
    baseline = work/"commitment_baseline"
    result = run(binary, schedule, policies, baseline)
    assert result.returncode == 0, result.stderr
    accepted, = [row for row in rows(baseline/"final_responses.csv") if row["event"]=="accepted"]

    readiness = schedule/"arrival_commitment_ready.tsv"
    readiness.write_text("0\t250\n")
    waited = work/"commitment_wait"
    result = run(binary, schedule, policies, waited)
    assert result.returncode == 0, result.stderr
    replies = rows(waited/"final_responses.csv")
    consent, = [row for row in replies if row["event"]=="pending_confirmation"]
    commitment, = [row for row in replies if row["event"]=="accepted"]
    assert (consent["rank"],consent["second"]) == (accepted["rank"],accepted["second"]), replies
    assert (commitment["rank"],commitment["second"]) == (accepted["rank"],"250"), replies

    readiness.write_text("0\t300\n")
    expired = work/"commitment_expired"
    result = run(binary, schedule, policies, expired)
    assert result.returncode == 0 and not rows(expired/"transplants.csv"), result.stderr
    readiness.write_text("0\t99\n")
    invalid = run(binary, schedule, policies, work/"invalid_commitment_ready")
    assert invalid.returncode == 1 and "Invalid donor commitment-ready time" in invalid.stderr, invalid


def check_quality_specific_clamp_odds(binary, fixture, work, policies):
    schedule = work/"clamp_quality_input"
    copytree(fixture, schedule)
    (schedule/"arrivals.tsv").write_text("0\t100\t100\n")
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join(
        "\t".join([*line.split()[:-1], "0.5"]) + "\n" for line in decisions.read_text().splitlines()))
    odds = schedule/"primary_clamp_odds_by_kdpi.tsv"
    odds.write_text("85\t-1\t1\n85\t0\t1e8\n100\t-1\t1\n100\t0\t1e-8\n")
    for kdpi,expected in ((85,"patient_called"),(86,"program_declined_primary")):
        (schedule/"arrival_kdpi.tsv").write_text(f"0\t{kdpi}\n")
        output = work/f"clamp_quality_{kdpi}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        events = rows(output/"focal_events.csv")
        assert [row["event"] for row in events if row["event"] in
                ("patient_called","program_declined_primary")] == [expected], events
    odds.write_text("85\t-1\t1\n85\t0\t1\n")
    invalid = run(binary, schedule, policies, work/"clamp_quality_incomplete")
    assert invalid.returncode == 1 and "through 100" in invalid.stderr, invalid


def check_primary_refusal_delays(binary, fixture, work, policies):
    schedule = work/"sampled_refusal_input"
    copytree(fixture, schedule)
    (schedule/"trace_primary_program_work").touch()
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join("\t".join([*line.split()[:-1], "0"]) + "\n"
                                 for line in decisions.read_text().splitlines()))
    table = schedule/"primary_refusal_delays.tsv"
    values = "".join(" ".join(map(str, (phase, band, *([1] * 128)))) + "\n"
                     for phase, band in product(range(2), range(3)))
    table.write_text(values)
    output = work/"sampled_refusal"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    refused = [row for row in rows(output/"primary_program_work.csv")
               if row["review_started"] != "-1"]
    assert refused and all(row["outcome"] == "program_reply" and
                           int(row["program_ended"]) - int(row["review_started"]) == 1 for row in refused), refused

    table.write_text(values[:-3])
    result = run(binary, schedule, policies, work/"sampled_refusal_truncated")
    assert result.returncode == 1 and "Invalid primary refusal delay sample" in result.stderr, result
    table.write_text(values)
    (schedule/"primary_refusal_cap.tsv").write_text("3\n")
    result = run(binary, schedule, policies, work/"sampled_refusal_conflict")
    assert result.returncode == 1 and "Choose refusal delay samples or fixed refusal caps" in result.stderr, result


def check_queued_refusal_phase(binary, fixture, work, policies):
    schedule = work/"queued_refusal_phase_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("600 1 4\n")
    (schedule/"arrival_supply.tsv").write_text("0 3\n")
    (schedule/"primary_review_start_delay.tsv").write_text("100\n")
    (schedule/"primary_refusal_cap.tsv").write_text("20\n")
    (schedule/"first_primary_refusal_cap.tsv").write_text("1\n")
    (schedule/"trace_primary_program_work").touch()
    (schedule/"initial_reply_clock.tsv").write_text("".join(
        f"{band} {sample} {delay} {delay}\n" for band, sample in product(range(7), range(128))
        for delay in [1 if band == 0 else 80]))
    decisions = schedule/"decisions.tsv"
    groups = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join(" ".join([*row, "1", "1" if row[0] == "0" else "0"]) + "\n" for row in groups))
    policy = work/"queued_refusal_phase_policy.tsv"
    fields = policies.read_text().split()[:22]
    fields[8:12] = ["100", "500", "500", "30"]
    policy.write_text(" ".join([*fields, "2"]) + "\n")

    output = work/"queued_refusal_phase"
    result = run(binary, schedule, policy, output)
    assert result.returncode == 0, result.stderr
    donor, = rows(output/"donors.csv")
    second, = [row for row in rows(output/"primary_program_work.csv") if row["rank"] == "2"]
    opened, started, ended = (int(second[key]) for key in ("offer_opened", "review_started", "program_ended"))
    assert opened < int(donor["first_acceptance_at"]) < started, (donor, second)
    assert ended - started == 1, second


def check_arrival_donor_demographics(binary, fixture, work, policies):
    schedule = work/"donor_demographics_input"
    copytree(fixture, schedule)
    candidates = schedule/"candidates.tsv"
    entries = [line.split() for line in candidates.read_text().splitlines()]
    for row in entries:
        row[24] = row[26] = "600"  # Maximum donor age, local and imported.
        row[31] = "25"  # Maximum donor BMI.
    candidates.write_text("".join("\t".join(row) + "\n" for row in entries))

    baseline = work/"donor_demographics_control"
    result = run(binary, schedule, policies, baseline)
    assert result.returncode == 0, result.stderr
    original, = rows(baseline/"donors.csv")
    assert int(original["ranked"]) > 0 and int(original["transplanted"]) > 0, original

    input_path = schedule/"arrival_donor_demographics.tsv"
    for label, values in (("age", "660 -1"), ("bmi", "-1 30"), ("exact_cutoff", "600 25")):
        input_path.write_text(f"0 {values}\n")
        output = work/f"donor_demographics_{label}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        observed, = rows(output/"donors.csv")
        if label == "exact_cutoff":
            assert (observed["ranked"], observed["transplanted"]) == (original["ranked"], original["transplanted"]), observed
        else:
            assert (observed["ranked"], observed["transplanted"]) == ("0", "0"), observed
    for label, values in (("duplicate", "0 -1 22\n0 450 -1\n"), ("invalid", "0 450 0\n")):
        input_path.write_text(values)
        result = run(binary, schedule, policies, work/f"donor_demographics_{label}")
        assert result.returncode == 1 and "Invalid arrival donor age or BMI" in result.stderr, result


def check_arrival_kidney_difficulty(binary, fixture, work, policies):
    schedule = work/"arrival_difficulty_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0 3\n")
    input_path = schedule/"arrival_kidney_difficulty.tsv"
    for count, pair in enumerate(((0, 0), (1, 0), (0, 1))):
        input_path.write_text(f"0 {pair[0]} {pair[1]}\n")
        output = work/f"arrival_difficulty_{count}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        donor, = rows(output/"donors.csv")
        assert int(donor["difficult_kidneys"]) == count and int(donor["recovered"]) == 2, donor

    for label, values in (("duplicate", "0 0 0\n0 0 1\n"), ("total", "0 0.8 0.3\n"),
                          ("negative", "0 -0.1 0\n"), ("truncated", "0 0\n"), ("donor", "1 0 1\n")):
        input_path.write_text(values)
        result = run(binary, schedule, policies, work/f"arrival_difficulty_invalid_{label}")
        assert result.returncode == 1 and "Invalid arrival kidney difficulty" in result.stderr, result

    (schedule/"arrival_supply.tsv").write_text("0 1\n")
    input_path.write_text("0 1 0\n")
    result = run(binary, schedule, policies, work/"arrival_difficulty_one_side")
    assert result.returncode == 1 and "requires two recovered kidneys" in result.stderr, result


def check_truncated_backup_rates(binary, fixture, work, policies):
    schedule = work/"backup_rates_input"
    copytree(fixture, schedule)
    (schedule/"backup.tsv").write_text("3600\t0.07\n14400\n")
    result = run(binary, schedule, policies, work/"truncated_backup_rates")
    assert result.returncode == 1 and "Invalid backup withdrawal rate" in result.stderr, result


def check_early_opening(binary, fixture, work, policies):
    schedule = work/"early_opening_input"
    copytree(fixture, schedule)
    (schedule/"arrivals.tsv").write_text("0\t100\t103\n")
    settings = policies.read_text().split()
    settings[1] = "1"
    settings[8] = "20"
    policy = work/"early_opening_policy.tsv"
    policy.write_text("\t".join(settings)+"\n")
    baseline = work/"before_early_opening"
    assert run(binary,schedule,policy,baseline).returncode == 0
    (schedule/"early_opening.tsv").write_text("reference\t0\t2\t1\t1\n")
    output = work/"with_early_opening"
    result = run(binary,schedule,policy,output)
    assert result.returncode == 0, result.stderr
    wave, = rows(output/"early_opening.csv")
    assert wave["second"] == "105" and wave["cold_seconds"] == "2", wave
    assert wave["programs"] == "1" and wave["candidates"] == "1", wave
    def prefix(folder):
        return [event for event in rows(folder/"focal_events.csv") if int(event["time"])<105]
    assert prefix(baseline) == prefix(output)


def check_ranked_batch(binary, fixture, work, policies):
    schedule = work/"ranked_batch_input"
    copytree(fixture,schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"clinical_responses.tsv").write_text(
        "0\t-1\t-1\t-1\t2\t1\t1\n0\t0\t-1\t-1\t25\t1\t1\n1\t-1\t-1\t-1\t1\t1\t1\n")
    baseline = work/"ranked_batch_baseline"
    result = run(binary,schedule,policies,baseline)
    assert result.returncode == 0, result.stderr
    settings = schedule/"ranked_batches.tsv"
    settings.write_text("reference\t51\t75\t1\t3\t40\n")
    excluded = work/"ranked_batch_excluded"
    result = run(binary,schedule,policies,excluded)
    assert result.returncode == 0, result.stderr
    assert rows(excluded/"ranked_batches.csv") == []
    for file in ("donors.csv","transplants.csv","focal_events.csv"):
        assert (excluded/file).read_bytes() == (baseline/file).read_bytes(), file

    settings.write_text("reference\t36\t75\t1\t3\t40\n")
    output = work/"ranked_batch"
    result = run(binary,schedule,policies,output)
    assert result.returncode == 0, result.stderr
    opened, settled = rows(output/"ranked_batches.csv")
    assert opened["threshold_rank"] == "0" and opened["candidates"] == "2", opened
    assert settled["consented"] == "2" and settled["assigned"] == "1", settled
    award, = rows(output/"transplants.csv")
    assert award["matched_rank"] == "1" and award["patient_acceptance_second"] == settled["deadline"], award

    readiness = schedule/"arrival_commitment_ready.tsv"
    confirmation = int(opened["deadline"]) + 20
    readiness.write_text(f"0\t{confirmation}\n")
    waited = work/"ranked_batch_wait"
    result = run(binary,schedule,policies,waited)
    assert result.returncode == 0, result.stderr
    original, pending, committed = rows(waited/"ranked_batches.csv")
    assert original == opened, original
    assert (pending["event"],pending["second"],pending["assigned"]) == ("awaiting_confirmation",opened["deadline"],"0"), pending
    assert (committed["second"],committed["deadline"],committed["consented"]) == (str(confirmation),opened["deadline"],"2"), committed
    award, = rows(waited/"transplants.csv")
    assert (award["matched_rank"],award["patient_acceptance_second"]) == ("1",str(confirmation)), award

    readiness.write_text("0\t300\n")
    expired = work/"ranked_batch_expired"
    result = run(binary,schedule,policies,expired)
    assert result.returncode == 0 and not rows(expired/"transplants.csv"), result.stderr


def check_cold_final_batch(binary, fixture, work, policies):
    schedule = work/"cold_final_batch_input"
    copytree(fixture,schedule)
    (schedule/"arrivals.tsv").write_text("0\t100\t103\n")
    (schedule/"reply_seconds.tsv").write_text("15\t15\n"*128)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"arrival_commitment_ready.tsv").write_text("0\t150\n")
    fields = policies.read_text().split()
    fields[1] = "1"
    fields[8] = "20"
    policy = work/"cold_final_batch_policy.tsv"
    policy.write_text("\t".join(fields)+"\n")
    (schedule/"cold_final_batches.tsv").write_text("reference\t36\t2\t0\t0\t24\n")
    output = work/"cold_final_batch"
    status = run(binary,schedule,policy,output)
    assert status.returncode == 0, status.stderr
    wave, = rows(output/"cold_final_batches.csv")
    assert (wave["trigger_second"],wave["second"],wave["cold_seconds"]) == ("105","105","2"), wave
    assert int(wave["unnotified"]) > 0 and int(wave["awaiting_initial"]) > 0, wave
    opened, waiting, settled = rows(output/"ranked_batches.csv")
    assert waiting["event"] == "awaiting_confirmation" and waiting["second"] == opened["deadline"], waiting
    award, = rows(output/"transplants.csv")
    assert award["matched_rank"] == "1" and award["patient_acceptance_second"] == settled["second"] == "150", award
    donor, = rows(output/"donors.csv")
    assert int(donor["candidate_notifications"]) >= int(wave["candidates"]), donor
    assert int(donor["distinct_programs"]) >= int(wave["programs"]), donor


def check_rank_program_odds(binary, fixture, work, policies):
    schedule = work/"rank_program_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join(
        "\t".join([*line.split()[:-1], "0.5"]) + "\n" for line in decisions.read_text().splitlines()))
    table = schedule/"program_proceed_odds_by_rank.tsv"
    table.write_text("2\n100\t1e-12\t1e-12\t1e12\t1e12\n")

    for name in ("sequential_rank_program", "batch_rank_program"):
        if name == "batch_rank_program":
            (schedule/"ranked_batches.tsv").write_text("reference\t36\t75\t1\t3\t40\n")
        output = work/name
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        award, = rows(output/"transplants.csv")
        assert award["matched_rank"] == "2", award

    table.write_text("2\n85\t1\t1\t2\t2\n")
    result = run(binary, schedule, policies, work/"rank_program_missing_kdpi")
    assert result.returncode == 1 and "must cover KDPI through 100" in result.stderr, result

    (schedule/"ranked_batches.tsv").unlink()
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    table.write_text("2\n100\t1e-120\t1e-120\t1e12\t1e12\n")
    transition = schedule/"program_proceed_rank_transition.tsv"
    transition.write_text("1\t3\n")
    output = work/"smooth_rank_program"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    award, = rows(output/"transplants.csv")
    assert award["matched_rank"] == "3", award

    for name, values in (("inverted", "3 1\n"), ("outside", "2 3\n"), ("trailing", "1 3 extra\n")):
        transition.write_text(values)
        result = run(binary, schedule, policies, work/f"rank_transition_{name}")
        assert result.returncode == 1 and "must straddle the configured deep rank" in result.stderr, result
    table.unlink()
    transition.write_text("1 3\n")
    result = run(binary, schedule, policies, work/"rank_transition_without_odds")
    assert result.returncode == 1 and "must straddle the configured deep rank" in result.stderr, result


def check_reused_program_refusal_screen(binary, fixture, work, policies):
    schedule = work/"reused_program_refusal_input"
    copytree(fixture, schedule)
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"arrival_information_ready.tsv").write_text("0\t100\n")
    candidates = schedule/"candidates.tsv"
    entries = [line.split() for line in candidates.read_text().splitlines()]
    entries[2][1] = entries[0][1]
    candidates.write_text("".join("\t".join(row)+"\n" for row in entries))
    decisions = schedule/"decisions.tsv"
    initial = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join("\t".join([*row,"1",".0001"])+"\n" for row in initial))
    design = list(product(range(2),range(3),range(128)))
    for name, values in (("outreach_waves.tsv",(1,20)),("outreach_ranges.tsv",(1,1,1))):
        (schedule/name).write_text("".join("\t".join(map(str,(*cell,*values)))+"\n" for cell in design))
    (schedule/"primary_refusal_cap.tsv").write_text("1\n")
    (schedule/"trace_final_responses").touch()
    for switches in ("group_provisional_refusals","reuse_program_refusal_screen"):
        (schedule/switches).touch()
        output = work/switches
        result = run(binary,schedule,policies,output)
        assert result.returncode == 0, result.stderr
        events = rows(output/"final_responses.csv")
        if switches == "group_provisional_refusals":
            assert any(x["event"]=="primary" and x["rank"]=="3" for x in events), events
        else:
            reused, = [x for x in events if x["event"]=="reused_grouped_no"]
            assert reused["rank"]=="3", reused
            assert any(x["event"]=="program_no" and x["rank"]=="2" for x in events), events
            assert not any(x["event"]=="primary" and x["rank"]=="3" for x in events), events
        (schedule/switches).unlink()

    (schedule/"group_provisional_refusals").touch()
    (schedule/"trace_ordinary_queue").touch()
    traced = work/"traced_ordinary_queue"
    result = run(binary, schedule, policies, traced)
    assert result.returncode == 0, result.stderr
    baseline = work/"group_provisional_refusals"
    for name in ("donors.csv", "transplants.csv", "waitlist.csv", "final_responses.csv"):
        assert (traced/name).read_bytes() == (baseline/name).read_bytes(), name
    waits = [(int(row["second"]), row["reason"]) for row in rows(traced/"ordinary_queue.csv")]
    expected = ("opening", "priority_notice", "initial_response", "primary_in_progress", "closed")
    assert waits == sorted(waits, key=lambda item: item[0]), waits
    assert all(any(reason == item for _, reason in waits) for item in expected), waits
    assert waits[-1][1] == "closed", waits
    assert sum(next_at - at for (at, reason), (next_at, _) in zip(waits, waits[1:])
               if reason == "priority_notice") > 0, waits
    (schedule/"trace_ordinary_queue").unlink()
    (schedule/"group_provisional_refusals").unlink()

    (schedule/"reuse_program_refusal_screen").touch()
    (schedule/"program_proceed_odds_by_rank.tsv").write_text("3\n100\t1\t1\t1e12\t1e12\n")
    output = work/"reused_screen_keeps_positive"
    result = run(binary,schedule,policies,output)
    assert result.returncode == 0, result.stderr
    placement, = rows(output/"transplants.csv")
    assert placement["matched_rank"]=="3", placement


def check_timed_program_clearance(binary, fixture, work, policies):
    schedule = work/"timed_clearance_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    (schedule/"arrival_information_ready.tsv").write_text("0\t160\n")
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    candidates = schedule/"candidates.tsv"
    entries = [line.split() for line in candidates.read_text().splitlines()]
    for row in entries[:3]:
        row[1] = "0"
    candidates.write_text("".join("\t".join(row) + "\n" for row in entries))
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join("\t".join([*line.split()[:-2], "1", ".0001"]) + "\n"
                                 for line in decisions.read_text().splitlines()))
    (schedule/"program_proceed_odds_by_rank.tsv").write_text("3\n100\t1\t1\t1e12\t1e12\n")
    (schedule/"trace_initial_responses").touch()
    (schedule/"trace_final_responses").touch()

    ordinary, screened = work/"timed_clearance_ordinary", work/"timed_clearance_active"
    result = run(binary, schedule, policies, ordinary)
    assert result.returncode == 0, result.stderr
    (schedule/"timed_program_clearance.tsv").write_text("20\n")
    result = run(binary, schedule, policies, screened)
    assert result.returncode == 0, result.stderr
    assert rows(screened/"initial_responses.csv") == rows(ordinary/"initial_responses.csv")
    events = rows(screened/"final_responses.csv")
    removed = [(row["rank"], row["second"]) for row in events if row["event"] == "timed_program_no"]
    assert removed == [("1", "120"), ("2", "120")], events
    assert [(row["rank"],row["event"]) for row in events if row["event"] == "accepted"] == [("3","accepted")]
    assert not any(row["rank"] in ("1","2") and row["event"] == "primary" for row in events)


def check_missing_priority_notice(binary, fixture, work, policies):
    schedule = work/"missing_priority_input"
    copytree(fixture, schedule)
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-50\n3\t4\t-1\n")
    (schedule/"arrival_supply.tsv").write_text("0\t1\n")
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join("\t".join([*line.split()[:-2],"1",".0001"])+"\n"
                                 for line in decisions.read_text().splitlines()))
    policy = schedule/"policies.tsv"
    fields = policies.read_text().split()
    fields[9:11] = ["1000","1000"]
    policy.write_text("\t".join(fields)+"\n")
    (schedule/"trace_initial_responses").touch()
    (schedule/"trace_final_responses").touch()
    cells = list(product(range(2),range(3),range(128)))
    (schedule/"outreach_waves.tsv").write_text("".join(f"{d}\t{phase}\t{sample}\t1\t180\n"
                                                    for d,phase,sample in cells))
    (schedule/"outreach_ranges.tsv").write_text("".join(f"{d}\t{phase}\t{sample}\t1\t2\t3\n"
                                                     for d,phase,sample in cells))
    (schedule/"outreach_positioned.tsv").write_text("".join(
        f"{d}\t{phase}\t-1\t2\t2\t3\t1\t0\t1\t0\t1\t0\t1\t0\n"
        if phase==0 else f"{d}\t{phase}\t-1\t1\t2\t3\t1\t0\t0\t0\t2\t0\t0\t0\n"
        for d,phase in product(range(2),range(3))))
    (schedule/"outreach_all_positions").touch()
    ordinary, earlier = work/"missing_priority_control",work/"missing_priority_enabled"
    result = run(binary,schedule,policy,ordinary)
    assert result.returncode==0,result.stderr
    (schedule/"priority_missing_notice.tsv").write_text("0\t500\t45\n")
    result = run(binary,schedule,policy,earlier)
    assert result.returncode==0,result.stderr
    events = rows(earlier/"initial_responses.csv")
    filled, = [row for row in events if row["event"]=="priority_missing_notice"]
    replies = rows(earlier/"final_responses.csv")
    refusal, = [row for row in replies if row["rank"]=="1" and row["event"]=="program_no"]
    assert (filled["rank"],filled["second"]) == ("2",refusal["second"]), events
    assert 160<=int(filled["second"])<280,events
    planned = [row["second"] for row in events if row["event"]=="notice" and row["rank"]=="4"]
    baseline = [row["second"] for row in rows(ordinary/"initial_responses.csv")
                if row["event"]=="notice" and row["rank"]=="4"]
    assert planned == baseline == ["280"], events
    primary = [int(row["rank"]) for row in replies if row["event"]=="primary"]
    assert primary == sorted(primary) == [1,2,3,4],primary

    (schedule/"priority_missing_notice.tsv").unlink()
    (schedule/"kidney_offer_filter_rates.tsv").write_text("".join(
        "\t".join([str(program), *([str(int(program == 1))]*32)]) + "\n" for program in range(3)))
    filtered = work/"fixed_priority_filter"
    result = run(binary,schedule,policy,filtered)
    assert result.returncode==0,result.stderr
    events = rows(filtered/"initial_responses.csv")
    replies = rows(filtered/"final_responses.csv")
    bypassed, = [row for row in events if row["rank"]=="2" and row["event"]=="fixed_filter_at_priority"]
    next_review, = [row for row in replies if row["rank"]=="3" and row["event"]=="primary"]
    assert next_review["second"] == bypassed["second"] and int(next_review["second"])<280, replies
    assert not any(row["rank"]=="2" and row["event"]=="notice" for row in events), events

    (schedule/"kidney_offer_filter_rates.tsv").unlink()
    (schedule/"arrivals.tsv").write_text("0\t100\t100\n")
    candidates = schedule/"candidates.tsv"
    profiles = [line.split() for line in candidates.read_text().splitlines()]
    profiles[2][1], profiles[4][1] = "1", "2"
    candidates.write_text("".join("\t".join(profile)+"\n" for profile in profiles))
    (schedule/"outreach_positioned.tsv").write_text("".join(
        f"{d}\t{phase}\t-1\t2\t2\t5\t1\t0\t1\t0\t1\t0\t1\t0\n"
        for d,phase in product(range(2),range(3))))
    (schedule/"priority_missing_notice.tsv").write_text("0\t500\t45\t2\n")
    grouped = work/"grouped_missing_priority"
    result = run(binary,schedule,policy,grouped)
    assert result.returncode==0,result.stderr
    events = rows(grouped/"initial_responses.csv")
    head, = [row for row in events if row["event"]=="priority_missing_notice"]
    member, = [row for row in events if row["event"]=="priority_grouped_missing_notice_member"]
    assert (head["rank"],member["rank"]) == ("2","3"), events
    assert head["second"] == member["second"] and 145<=int(head["second"])<280, events
    primary = [int(row["rank"]) for row in rows(grouped/"final_responses.csv") if row["event"]=="primary"]
    assert primary == [1,2,3,4], primary

    for cap in ("0", "-1", "2147483648", "2 extra"):
        (schedule/"priority_missing_notice.tsv").write_text(f"0\t500\t45\t{cap}\n")
        result = run(binary,schedule,policy,work/f"invalid_notice_cap_{cap}")
        assert result.returncode==1 and "Invalid" in result.stderr, result


def check_wave_at_program_limit(binary, fixture, work, policies):
    schedule = work / "wave_at_program_limit"
    copytree(fixture, schedule)
    (schedule / "listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-50\n")
    (schedule / "arrivals.tsv").write_text("0\t100\t100\n")
    (schedule / "arrival_supply.tsv").write_text("0\t1\n")
    candidates = schedule / "candidates.tsv"
    profiles = [line.split() for line in candidates.read_text().splitlines()]
    profiles[2][1] = profiles[0][1]
    candidates.write_text("".join("\t".join(row) + "\n" for row in profiles))
    (schedule / "outreach_waves.tsv").write_text("".join(
        f"{dcd}\t{phase}\t{sample}\t1\t180\n"
        for dcd, phase, sample in product(range(2), range(3), range(128))))
    (schedule / "kidney_offer_filter_rates.tsv").write_text("".join(
        "\t".join([str(program), *([str(int(program == 1))] * 32)]) + "\n"
        for program in range(1 + max(int(row[1]) for row in profiles))))
    (schedule / "trace_initial_responses").touch()
    output = work / "wave_at_program_limit_output"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    notices = [(row["rank"], row["second"]) for row in rows(output / "initial_responses.csv")
               if row["event"] == "notice"]
    assert notices == [("1", "100"), ("3", "100")], notices
    donor, = rows(output / "donors.csv")
    assert donor["program_notices"] == "1", donor


def check_donor_program_proceed(binary, fixture, work, policies):
    schedule = work/"donor_program_proceed_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t3\n")
    (schedule/"arrival_information_ready.tsv").write_text("0\t100\n")
    (schedule/"trace_initial_responses").touch()
    (schedule/"trace_final_responses").touch()
    (schedule/"group_provisional_refusals").touch()
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join("\t".join([*line.split()[:-2], "1", ".5"]) + "\n"
                                 for line in decisions.read_text().splitlines()))
    weights = schedule/"donor_program_proceed.tsv"
    cells = list(product(range(4), range(2), range(24)))
    for name, odds in (("no_model", None), ("neutral", 1), ("low", 1e-12), ("high", 1e12)):
        if odds is not None:
            weights.write_text("".join(f"{quality}\t{dcd}\t{node}\t{(node+1)/24:.17g}\t{odds:.17g}\n"
                                       for quality, dcd, node in cells))
        output = work/f"donor_program_{name}"
        result = run(binary, schedule, policies, output)
        assert result.returncode == 0, result.stderr
        if name == "neutral":
            for file in ("donors.csv", "transplants.csv", "initial_responses.csv", "final_responses.csv"):
                assert (output/file).read_bytes() == (work/"donor_program_no_model"/file).read_bytes(), file
        elif name == "low":
            assert not rows(output/"transplants.csv")
            assert any(row["event"] == "yes" for row in rows(output/"initial_responses.csv"))
        elif name == "high":
            assert {row["side"] for row in rows(output/"transplants.csv")} == {"left", "right"}
            assert all(row["event"] != "grouped_no" for row in rows(output/"final_responses.csv"))
    weights.write_text("0 0 0 .5 1\n")
    result = run(binary, schedule, policies, work/"invalid_donor_program_odds")
    assert result.returncode == 1 and "donor_program_proceed.tsv" in result.stderr, result


def check_group_after_mate_placement(binary, fixture, work, policies):
    schedule = work/"placed_mate_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0\t3\n")
    (schedule/"arrival_information_ready.tsv").write_text("0\t160\n")
    (schedule/"listings.tsv").write_text("0\t0\t-12000\n1\t1\t-5000\n2\t2\t-1\n")
    (schedule/"primary_review_start_delay.tsv").write_text("10\n")
    (schedule/"transplant_seconds.tsv").write_text("1\n"*128)
    (schedule/"group_provisional_refusals").touch()
    (schedule/"trace_kidney_side_stages").touch()
    (schedule/"trace_final_responses").touch()
    difficulty = schedule/"kidney_difficulty.tsv"
    difficulty.write_text("".join(f"{paired}\t{quality}\t{dcd}\t0\t{paired}\n"
                                  for paired, quality, dcd in product(range(2), range(4), range(2))))
    candidates = schedule/"candidates.tsv"
    entries = [line.split() for line in candidates.read_text().splitlines()]
    for row in entries[:3]:
        row[1] = "0"
    candidates.write_text("".join("\t".join(row) + "\n" for row in entries))
    decisions = schedule/"decisions.tsv"
    fields = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join("\t".join([*row, "1", "1" if row[0] == "0" else ".95"]) + "\n" for row in fields))
    policy = work/"placed_mate_policy.tsv"
    policy_values = policies.read_text().split()
    policy_values[19] = "1e-10"
    policy.write_text("\t".join(policy_values)+"\n")

    baseline = work/"placed_mate_baseline"
    result = run(binary, schedule, policy, baseline)
    assert result.returncode == 0, result.stderr
    (schedule/"group_after_mate_placement").touch()
    adjusted = work/"placed_mate_group"
    result = run(binary, schedule, policy, adjusted)
    assert result.returncode == 0, result.stderr
    placed, = rows(adjusted/"transplants.csv")
    assert rows(baseline/"transplants.csv") == [placed], placed
    closed, = [row for row in rows(adjusted/"final_responses.csv") if row["event"]=="placed_mate_grouped_no"]
    assert closed["rank"]=="3" and int(closed["second"]) >= int(placed["absolute_second"]), closed
    before = [row for row in rows(baseline/"kidney_side_stages.csv") if row["stage"]=="primary"]
    after = [row for row in rows(adjusted/"kidney_side_stages.csv") if row["stage"]=="primary"]
    assert len(after)==2 and len(before)==3, (before, after)
    assert {row["disposition"] for row in rows(adjusted/"forecast_kidney_progress.csv")}=={"transplanted","expired"}


def check_group_when_all_sides_difficult(binary, fixture, work, policies):
    schedule = work/"all_difficult_input"
    copytree(fixture, schedule)
    (schedule/"arrival_supply.tsv").write_text("0 3\n")
    (schedule/"arrival_information_ready.tsv").write_text("0 160\n")
    (schedule/"listings.tsv").write_text("0 0 -12000\n1 1 -5000\n2 2 -1\n")
    (schedule/"group_provisional_refusals").touch()
    (schedule/"trace_final_responses").touch()
    candidates = schedule/"candidates.tsv"
    entries = [line.split() for line in candidates.read_text().splitlines()]
    for row in entries[:3]:
        row[1] = "0"
    candidates.write_text("".join("\t".join(row) + "\n" for row in entries))
    decisions = schedule/"decisions.tsv"
    groups = [line.split()[:-2] for line in decisions.read_text().splitlines()]
    decisions.write_text("".join(" ".join([*row, "1", ".95"]) + "\n" for row in groups))
    policy = work/"all_difficult_policy.tsv"
    fields = policies.read_text().split()
    fields[19] = "1e-10"
    policy.write_text(" ".join(fields) + "\n")
    table = schedule/"arrival_kidney_difficulty.tsv"
    flag = schedule/"group_when_all_sides_difficult"
    for name, samples in (("both", "0 0 1\n"), ("one", "0 1 0\n")):
        table.write_text(samples)
        baseline = work/f"difficult_{name}_baseline"
        result = run(binary, schedule, policy, baseline)
        assert result.returncode == 0, result.stderr
        flag.touch()
        treated = work/f"difficult_{name}_grouped"
        result = run(binary, schedule, policy, treated)
        assert result.returncode == 0, result.stderr
        flag.unlink()
        baseline_events, treated_events = (rows(output/"final_responses.csv") for output in (baseline, treated))
        added = {row["rank"] for row in treated_events if row["event"] == "all_difficult_grouped_no"}
        if name == "both":
            assert added and added <= {row["rank"] for row in baseline_events if row["event"] == "program_no"}, added
        else:
            assert treated_events == baseline_events
        assert rows(treated/"transplants.csv") == rows(baseline/"transplants.csv")


def check_original_rank_head(binary, fixture, work, policies):
    schedule = work/"rank_head_input"
    copytree(fixture, schedule)
    (schedule/"opening_cpra.tsv").write_text("0\t0.995\n")
    baseline = work/"rank_head_baseline"
    result = run(binary, schedule, policies, baseline)
    assert result.returncode == 0, result.stderr
    trace = schedule/"trace_original_rank_head.tsv"
    trace.write_text("1\n")
    output = work/"rank_head"
    result = run(binary, schedule, policies, output)
    assert result.returncode == 0, result.stderr
    for name in ("donors.csv", "transplants.csv", "waitlist.csv"):
        assert (output/name).read_bytes() == (baseline/name).read_bytes(), name
    first, = rows(output/"original_rank_head.csv")
    assert (first["rank"], first["tier"], first["person"], first["score_source"],
            float(first["cpra"])) == ("1", "2", "0", "documented", .995), first
    for name, config in (("zero", "0\n"), ("extra", "1 2\n")):
        trace.write_text(config)
        result = run(binary, schedule, policies, work/f"rank_head_{name}")
        assert result.returncode == 1 and "one positive rank limit" in result.stderr, result


def check_rank_typing(binary, fixture, work, policies):
    schedule = work/"rank_typing_input"
    copytree(fixture, schedule)
    (schedule/"trace_original_rank_head.tsv").write_text("10\n")
    # The first candidate has a sampled zero mismatch. Another opening candidate is excluded.
    antigens = schedule/"antigens.bin"
    flags = bytearray(antigens.read_bytes())
    flags[0], flags[1], flags[3] = 6, 0, 1
    antigens.write_bytes(flags)
    before = work/"rank_typing_baseline"
    result = run(binary, schedule, policies, before)
    assert result.returncode == 0, result.stderr
    typing = schedule/"kidney_rank_typing.tsv"
    inputs = ("donor 0 1 0 1 0 1 0\nregistration 0 2 0 2 0 2 0\n"
              "registration 1 1 0 1 0 1 0\nregistration 3 1 0 1 0 1 0\n")
    typing.write_text(inputs)
    after = work/"rank_typing_treatment"
    result = run(binary, schedule, policies, after)
    assert result.returncode == 0, result.stderr
    for folder, expected in ((before, [("0", "1"), ("1", "0")]),
                             (after, [("1", "1"), ("0", "0")])):
        head = [(row["listing"], row["zero_abdr"]) for row in rows(folder/"original_rank_head.csv")
                if row["listing"] in ("0", "1", "3")]
        assert head == expected, head
    typing.write_text(inputs + "registration 1 1 0 1 0 1 0\n")
    result = run(binary, schedule, policies, work/"duplicate_rank_typing")
    assert result.returncode == 1 and "duplicate kidney rank typing row" in result.stderr, result


def check_opening_epts(binary, fixture, work, policies):
    schedule = work/"opening_epts_input"
    copytree(fixture, schedule)
    (schedule/"run.tsv").write_text("10000\t-1\t4\n")
    (schedule/"arrivals.tsv").write_text("0\t100\t160\n0\t350\t400\n")
    (schedule/"snapshot_activity.tsv").write_text("0\t1\n1\t1\n3\t1\n")
    decisions = schedule/"decisions.tsv"
    decisions.write_text("".join("\t".join([*line.split()[:-1], "0"]) + "\n"
                               for line in decisions.read_text().splitlines()))
    donors = schedule/"donors.tsv"
    donor = donors.read_text().split()

    def ranks(out):
        result = run(binary, schedule, policies, work/out)
        assert result.returncode == 0, result.stderr
        return [row["rank_hash"] for row in rows(work/out/"donors.csv")]

    timeline = schedule/"epts_priority.tsv"
    for kdpi in (20, 20.01):
        donor[3] = str(kdpi)
        donors.write_text("\t".join(donor) + "\n")
        baseline = ranks(f"epts_prepared_{kdpi}")
        timeline.write_text("*\t1\t0\t1\n*\t1\t350\t0\n")
        updated = ranks(f"epts_scheduled_{kdpi}")
        assert len(baseline) == len(updated) == 2
        assert (updated[0] == baseline[0]) == (kdpi > 20), (updated, baseline)
        assert updated[1] == baseline[1], (updated, baseline)
        timeline.unlink()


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

        check_long_schedule(binary, fixture, work, placements)
        check_repeat_matching_record(binary, fixture, work)
        check_arrival_typing(binary, fixture, work, placements)
        age_fixture = work/"surgery_age_input"
        copytree(fixture, age_fixture)
        year = 365*86400
        opening = {i for i, row in enumerate((age_fixture/"listings.tsv").read_text().splitlines())
                   if int(row.split()[2]) <= 0}
        (age_fixture/"score_birthdays.tsv").write_text(
            "".join(f"{i}\t{-59*year}\t{-52*year}\n" for i in sorted(opening)))
        age_control = work/"surgery_age_control"
        assert run(binary, age_fixture, policies, age_control).returncode == 0
        (age_fixture/"trace_surgery_age").touch()
        age_output = work/"surgery_age_output"
        result = run(binary, age_fixture, policies, age_output)
        assert result.returncode == 0, result.stderr
        aged = rows(age_output/"transplants.csv")
        measured = [row for row in aged if int(row["listing"]) in opening]
        assert measured and all(float(row["age_at_transplant"]) > 69 for row in measured), aged
        assert any(float(row["age_at_listing"]) < 65 for row in measured), measured
        for row in aged:
            row.pop("age_at_transplant")
        assert aged == rows(age_control/"transplants.csv")

        ordinary_policies = work/"ordinary_policies.tsv"
        ordinary_policies.write_text(policies.read_text().splitlines()[0].rsplit("\t", 1)[0] + "\t0\n")
        check_arrival_donor_demographics(binary, fixture, work, ordinary_policies)
        check_arrival_kidney_difficulty(binary, fixture, work, ordinary_policies)
        check_dual_transport(binary, fixture, work, ordinary_policies)
        check_transport_clock_order(binary, fixture, work, ordinary_policies)
        check_arrival_transport_origin(binary, fixture, work, ordinary_policies)
        check_priority_notice(binary, fixture, work, ordinary_policies)
        check_single_priority_notice(binary, fixture, work, ordinary_policies)
        check_original_list_closure(binary, fixture, work, ordinary_policies)
        check_grouped_initial_replies(binary, fixture, work, ordinary_policies)
        check_completed_final_check(binary, fixture, work, ordinary_policies)
        check_primary_clamp_odds(binary, fixture, work, ordinary_policies)
        check_primary_program_teams(binary, fixture, work, ordinary_policies)
        check_information_and_review_start(binary, fixture, work, ordinary_policies)
        check_donor_commitment_ready(binary, fixture, work, ordinary_policies)
        check_quality_specific_clamp_odds(binary, fixture, work, ordinary_policies)
        check_primary_refusal_delays(binary, fixture, work, ordinary_policies)
        check_queued_refusal_phase(binary, fixture, work, ordinary_policies)
        check_truncated_backup_rates(binary, fixture, work, ordinary_policies)
        check_early_opening(binary, fixture, work, ordinary_policies)
        check_ranked_batch(binary, fixture, work, ordinary_policies)
        check_cold_final_batch(binary, fixture, work, ordinary_policies)
        check_opening_epts(binary, fixture, work, ordinary_policies)
        check_rank_program_odds(binary, fixture, work, ordinary_policies)
        check_original_rank_head(binary, fixture, work, ordinary_policies)
        check_rank_typing(binary, fixture, work, ordinary_policies)
        check_reused_program_refusal_screen(binary, fixture, work, ordinary_policies)
        check_timed_program_clearance(binary, fixture, work, ordinary_policies)
        check_missing_priority_notice(binary, fixture, work, ordinary_policies)
        check_wave_at_program_limit(binary, fixture, work, ordinary_policies)
        check_donor_program_proceed(binary, fixture, work, ordinary_policies)
        check_group_after_mate_placement(binary, fixture, work, ordinary_policies)
        check_group_when_all_sides_difficult(binary, fixture, work, ordinary_policies)
        standard_output = work/"ordinary_output"
        result = run(binary, fixture, ordinary_policies, standard_output)
        assert result.returncode == 0, result.stderr
        trace_fixture = work/"frontier_input"
        copytree(fixture, trace_fixture)
        (trace_fixture/"trace_first_acceptance_frontier").touch()
        (trace_fixture/"trace_provisional_progress").touch()
        (trace_fixture/"trace_rank_stage_time.tsv").write_text("2\n")
        (trace_fixture/"trace_initial_responses").touch()
        (trace_fixture/"trace_final_responses").touch()
        trace_output = work/"frontier_output"
        result = run(binary, trace_fixture, ordinary_policies, trace_output)
        assert result.returncode == 0, result.stderr
        for name in ("donors.csv", "transplants.csv", "waitlist.csv"):
            assert (trace_output/name).read_bytes() == (standard_output/name).read_bytes(), name
        provisional, = rows(trace_output/"provisional_progress.csv")
        assert (provisional["finished"], provisional["placed"], provisional["promoted"]) == ("1", "2", "2"), provisional
        endpoints = ("promoted", "withdrawn", "grouped_refused", "closed_unavailable", "closed_other",
                     "waiting_active", "waiting_held", "waiting_inactive")
        assert int(provisional["entered"]) == sum(int(provisional[name]) for name in endpoints), provisional
        stage_times = rows(trace_output/"rank_stage_times.csv")
        assert [row["stage"] for row in stage_times] == [
            "noticed", "provisional_yes", "primary", "patient_called", "accepted", "transplanted",
        ], stage_times
        assert all(row["donor"] == "0" and row["threshold"] == row["rank"] == "2" for row in stage_times), stage_times
        seconds = [int(row["second"]) for row in stage_times]
        assert seconds == sorted(seconds), stage_times
        frontier, = rows(trace_output/"first_acceptance_frontier.csv")
        first_acceptance = min(rows(trace_output/"transplants.csv"), key=lambda row: int(row["patient_acceptance_second"]))
        assert frontier["first_acceptance"] == first_acceptance["patient_acceptance_second"], frontier
        assert frontier["first_acceptance_rank"] == first_acceptance["matched_rank"], frontier
        assert int(frontier["deepest_patient_call"]) >= int(frontier["first_acceptance_rank"]), frontier

        responses = rows(trace_output/"initial_responses.csv")
        for rank in ("1", "2"):
            pair = [row for row in responses if row["rank"] == rank]
            assert [row["event"] for row in pair] == ["notice", "yes"], pair
            assert 0 <= int(pair[1]["second"]) - int(pair[0]["second"]) <= 3600, pair

        decisions = rows(trace_output/"final_responses.csv")
        for rank in ("1", "2"):
            decision = [row for row in decisions if row["rank"] == rank]
            assert [row["event"] for row in decision] == ["primary", "patient_called", "accepted"], decision
            dates = [int(row["second"]) for row in decision]
            assert dates == sorted(dates), decision

        remaining_input = work/"remaining_kidney_review_input"
        copytree(trace_fixture, remaining_input)
        delay_file = remaining_input/"remaining_kidney_review_delay.tsv"
        delay_file.write_text("30\n")
        remaining = work/"remaining_kidney_review"
        result = run(binary, remaining_input, ordinary_policies, remaining)
        assert result.returncode == 0, result.stderr
        after = rows(remaining/"final_responses.csv")
        assert [row for row in after if row["rank"] == "1"] == [row for row in decisions if row["rank"] == "1"], after
        second_primary, = [row for row in after if row["rank"] == "2" and row["event"] == "primary"]
        assert int(second_primary["second"]) == int(first_acceptance["patient_acceptance_second"]) + 30, after
        assert rows(remaining/"initial_responses.csv") == responses
        assert len(rows(remaining/"transplants.csv")) == 2
        delay_file.write_text("86400\n")
        expired_remaining = work/"delay_past_remaining_allocation"
        result = run(binary, remaining_input, ordinary_policies, expired_remaining)
        assert result.returncode == 0, result.stderr
        assert [row["matched_rank"] for row in rows(expired_remaining/"transplants.csv")] == ["1"]
        delay_file.write_text("-1\n")
        invalid = run(binary, remaining_input, ordinary_policies, work/"invalid_remaining_review_delay")
        assert invalid.returncode == 1 and "Remaining kidney review delay" in invalid.stderr, invalid

        delay_file.unlink()
        distribution = remaining_input/"remaining_kidney_confirmation.tsv"
        standard = rows(trace_output/"transplants.csv")
        wait = 30 if standard[0]["center"] == standard[1]["center"] else 45
        for sample in ("0\t0\n", "30\t45\n"):
            distribution.write_text(sample*32)
            target = work/f"remaining_confirmation_{sample.split()[0]}"
            result = run(binary, remaining_input, ordinary_policies, target)
            assert result.returncode == 0, result.stderr
            assert rows(target/"initial_responses.csv") == responses
            if sample.startswith("0"):
                assert rows(target/"transplants.csv") == standard
            else:
                primary, = [row for row in rows(target/"final_responses.csv")
                            if row["rank"] == "2" and row["event"] == "primary"]
                assert int(primary["second"]) == int(first_acceptance["patient_acceptance_second"]) + wait, primary
        distribution.write_text("0\t0\n"*31)
        result = run(binary, remaining_input, ordinary_policies, work/"truncated_confirmation_clock")
        assert result.returncode == 1 and "Remaining kidney confirmation requires 32" in result.stderr, result

        interest_fixture = work/"interest_by_notice_phase_input"
        copytree(trace_fixture, interest_fixture)
        decisions = interest_fixture/"decisions.tsv"
        decisions.write_text("".join(" ".join([*cells[:4], ".5", *cells[5:]]) + "\n"
                                     for cells in map(str.split, decisions.read_text().splitlines())))
        interest = interest_fixture/"initial_interest_odds_by_rank.tsv"
        interest.write_text("1 1000000000000 0.000000000001\n2147483647 1 1\n")
        for clamp, expected in ((160, "yes"), (100, "no")):
            (interest_fixture/"arrivals.tsv").write_text(f"0 100 {clamp}\n")
            outcome = work/f"interest_phase_{clamp}"
            result = run(binary, interest_fixture, ordinary_policies, outcome)
            assert result.returncode == 0, result.stderr
            rank_one = [row for row in rows(outcome/"initial_responses.csv") if row["rank"] == "1"]
            assert [row["event"] for row in rank_one] == ["notice", expected], rank_one
            assert rank_one[0]["second"] == "100", rank_one
        interest.write_text("100 1 1\n")
        invalid_interest = run(binary, interest_fixture, ordinary_policies, work/"incomplete_initial_odds")
        assert invalid_interest.returncode == 1, invalid_interest
        assert "Initial interest odds must cover every rank" in invalid_interest.stderr, invalid_interest

        grouped = work/"grouped_outreach_input"
        copytree(fixture, grouped)
        wave_cells = list(product(range(2), range(3), range(128)))
        (grouped/"outreach_waves.tsv").write_text("".join(
            f"{dcd} {phase} {sample} 1 180\n" for dcd, phase, sample in wave_cells))
        (grouped/"outreach_ranges.tsv").write_text("".join(
            f"{dcd} {phase} {sample} 1 1 1\n" for dcd, phase, sample in wave_cells))
        (grouped/"trace_rank_stage_time.tsv").write_text("2\n")
        priority_window = grouped/"priority_notice_window.tsv"
        for trial, config, expected in (
            ("control", "", "280"), ("within", "0 80 75", "175"),
            ("before", "25 80 75", "280"), ("too_late", "0 15 75", "280"),
        ):
            if config:
                priority_window.write_text(config + "\n")
            output = work/f"priority_window_{trial}"
            result = run(binary, grouped, ordinary_policies, output)
            assert result.returncode == 0, result.stderr
            notice, = [row for row in rows(output/"rank_stage_times.csv") if row["stage"] == "noticed"]
            assert notice["second"] == expected, (trial, notice)
        priority_window.write_text("25 25 75\n")
        result = run(binary, grouped, ordinary_policies, work/"invalid_priority_window")
        assert result.returncode == 1 and "Invalid priority notice window" in result.stderr, result
        priority_window.unlink()

        (grouped/"outreach_sequence.tsv").write_text("".join(
            f"{dcd} {kidneys} {phase} {sample} 1 5\n"
            for dcd, kidneys, phase, sample in product(range(2), (1, 2), range(28), range(128))))
        grouped_output = work/"grouped_outreach_output"
        result = run(binary, grouped, ordinary_policies, grouped_output)
        assert result.returncode == 0, result.stderr
        allocated, = rows(grouped_output/"donors.csv")
        assert int(allocated["notice_waves"]) >= 2, allocated

        (grouped/"outreach_ranges.tsv").unlink()
        invalid = run(binary, grouped, ordinary_policies, work/"invalid_sequence")
        assert invalid.returncode == 1 and "Outreach continuation requires grouped outreach" in invalid.stderr, invalid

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
