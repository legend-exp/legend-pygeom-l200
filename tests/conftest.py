from __future__ import annotations

import os
from pathlib import Path


def pytest_terminal_summary(terminalreporter) -> None:
    """Group the failed remage overlap checks by problem.

    pytest hook, called after all tests ran, to add a section to the terminal
    summary. On GitHub Actions, also written to the job summary, and failures as
    error annotations.
    """
    # problem -> IDs of the tests that have it
    groups: dict[str, set[str]] = {}
    for rep in terminalreporter.stats.get("failed", []):
        # only the remage checks, and only failures of the test body (not of fixtures)
        if "test_perf.py" not in rep.nodeid or rep.when != "call":
            continue
        test_name = rep.nodeid.partition("::")[2]
        if not test_name.startswith(("test_overlaps", "test_surface_overlaps")):
            continue
        # problem keys: set by check_remage_output() in test_perf.py; for other
        # failures, fall back to the first line of the failure message
        crash = getattr(rep.longrepr, "reprcrash", None)
        keys = dict(rep.user_properties).get("remage_findings") or [
            crash.message.splitlines()[0][:120] if crash else "see the test failure"
        ]
        for key in keys:
            groups.setdefault(key, set()).add(test_name)

    if not groups:
        return

    # print one entry per problem, and collect the rows of the Markdown table
    terminalreporter.section("remage checks: problems by geometry")
    rows = []
    for key, test_set in sorted(groups.items()):
        tests = sorted(test_set)
        where = f"({len(tests)}): {' '.join(tests)}"
        terminalreporter.write_line(key)
        terminalreporter.write_line(f"    {where}")
        rows.append(f"| {key} | {len(tests)} | {' '.join(tests)} |")

        if os.getenv("GITHUB_ACTIONS") == "true":
            # GitHub workflow command: shown as an error annotation on the run page,
            # %0A is a line break
            terminalreporter.write_line(f"::error title=remage check failed::{key}%0A{where}")

    # on GitHub Actions, Markdown appended to this file is shown on the run page
    if summary := os.getenv("GITHUB_STEP_SUMMARY"):
        with Path(summary).open("a") as f:
            f.write(
                "### remage checks: problems by geometry\n\n"
                "| Problem | N | Tests |\n"
                "|---|---|---|\n" + "\n".join(rows) + "\n\n"
            )
