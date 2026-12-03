from __future__ import annotations

import logging
import os
import re
from collections import Counter

import pygeomtools
import pytest

public_geom = os.getenv("LEGEND_METADATA", "") == ""

cfgs_to_overlap_test = {
    "public": {"config": {}, "public_geometry": True},
}
if not public_geom:
    cfgs_to_overlap_test |= {
        "cfg01": {"config": {}, "public_geometry": False},
        "cfg06": {"config": {"metadata_timestamp": "20241217T094846Z"}, "public_geometry": False},
        "cfg09": {"config": {"metadata_timestamp": "20250716T161517Z"}, "public_geometry": False},
    }

for cfg in list(cfgs_to_overlap_test.keys()):
    cfgs_to_overlap_test[f"{cfg}_detailed"] = cfgs_to_overlap_test[cfg] | {"use_detailed_fiber_model": True}

# optional PEN microshrouds around all detectors.
microshroud_cfg = {"hpge_microshrouds": {"detectors": "all"}}
cfgs_to_overlap_test["public_microshroud"] = {"config": microshroud_cfg, "public_geometry": True}
if not public_geom:
    cfgs_to_overlap_test |= {
        "cfg01_microshroud": {"config": microshroud_cfg, "public_geometry": False},
        "cfg09_microshroud": {
            "config": {"metadata_timestamp": "20250716T161517Z"} | microshroud_cfg,
            "public_geometry": False,
        },
    }

pytestmark = pytest.mark.needs_remage


def overlap_findings(log: str) -> list[tuple[str, str]]:
    """Return the problems found in the remage output `log`, as (key, detail).

    The key names the problem without numbers (e.g. the overlapping volume
    pair) so that it is the same for all geometries that have it. Reports each
    Geant4 overlap warning (GeomVol1002) and, for the geantino check, the first
    error of each geantino with the number of geantinos that hit it. Later
    errors of a geantino follow from its first one. remage warnings are reported
    only if nothing else is found.
    """
    findings = []

    for block in re.findall(r"G4Exception-START.*?G4Exception-END", log, re.DOTALL):
        lines = [line.strip() for line in block.splitlines()[1:-1]]
        code = lines[0].removeprefix("*** G4Exception : ")
        text = " ".join(
            line for line in lines[1:] if line and not line.startswith(("issued by", "NOTE:", "***"))
        )
        volumes = sorted(set(re.findall(r"(\w+)(?::\d+)? \(G4\w+\)", text)))
        key = f"{code}: {' ↔ '.join(volumes)}" if volumes else f"{code}: {text}"
        findings.append((key, f"{code}: {text}"))

    first_errors: dict[str, tuple[str, str]] = {}
    other: Counter[str] = Counter()
    warnings: Counter[str] = Counter()
    for line in log.splitlines():
        m = re.match(r"^\[Error ---> \[(\d+)\] (.*?), steps: (.*)$", line)
        if m:
            first_errors.setdefault(m[1], (m[2], m[3].strip()))
        elif re.match(r"^\[(Error|Fatal)\b", line):
            other[line.strip()] += 1
        elif line.startswith("[Warning"):
            warnings[line.strip()] += 1

    errors = Counter(msg for msg, _ in first_errors.values())
    for msg, n in errors.most_common():
        steps = next(s for m, s in first_errors.values() if m == msg)
        m = re.match(r"post-step (\w+) is no daughter of pre-step (\w+)", msg)
        key = f"geantino: {' ↔ '.join(sorted(m.groups()))}" if m else msg
        findings.append((key, f"{msg} ({n} geantinos, e.g. steps: {steps})"))

    for counts in (other, warnings):
        findings += [(line, f"{line} (x{n})" if n > 1 else line) for line, n in counts.items()]
        if findings:
            break

    return findings


def check_remage_output(request, capfd, ec: int, ok_codes: tuple[int, ...]) -> None:
    """Fail the test with the problems found in the remage output, if any."""
    out, err = capfd.readouterr()
    if ec in ok_codes:
        return

    findings = overlap_findings(out + err)
    request.node.user_properties.append(("remage_findings", sorted({key for key, _ in findings})))

    report = [detail for _, detail in findings] or [
        "no problem found in the remage output, last lines:",
        *(out + err).splitlines()[-20:],
    ]
    pytest.fail(
        f"remage exit code {ec}\n" + "\n".join(f"  {line}" for line in report),
        pytrace=False,
    )


@pytest.fixture(params=list(cfgs_to_overlap_test.keys()))
def gdml_file_for_overlap_check(tmp_path, request):
    from pygeoml200 import core

    registry = core.construct(**cfgs_to_overlap_test[request.param])

    gdml_file = tmp_path / f"l200-{request.param}.gdml"
    logging.getLogger("pyg4ometry").setLevel(logging.ERROR)
    pygeomtools.write_pygeom(registry, gdml_file)

    return gdml_file


@pytest.fixture
def gdml_file(tmp_path):
    from pygeoml200 import core

    registry = core.construct(config={}, public_geometry=public_geom)

    gdml_file = tmp_path / "l200-default.gdml"
    logging.getLogger("pyg4ometry").setLevel(logging.ERROR)
    pygeomtools.write_pygeom(registry, gdml_file)

    return gdml_file


@pytest.fixture(params=["default", "microshroud"])
def gdml_file_for_surface_check(tmp_path, request):
    from pygeoml200 import core

    registry = core.construct(
        assemblies=core.DEFINED_ASSEMBLIES - {"fibers"},
        config={
            "watertank_no_pmts": True,
            **(microshroud_cfg if request.param == "microshroud" else {}),
        },
        public_geometry=public_geom,
    )

    gdml_file = tmp_path / f"l200-surface-overlap-check-{request.param}.gdml"
    logging.getLogger("pyg4ometry").setLevel(logging.ERROR)
    pygeomtools.write_pygeom(registry, gdml_file)

    return gdml_file


def _extract_stats(text):
    pattern = r"average event processing time.*?=\s*([\d.]+)\s*events/second"
    m = re.search(pattern, text, flags=re.DOTALL | re.IGNORECASE)
    assert m is not None
    event_rate = float(m.group(1))

    pattern = r"""
    run\ time\ was
    \s*
    (\d+)\ days?,\s*
    (\d+)\ hours?,\s*
    (\d+)\ minutes?\s*and\s*
    (\d+)\ seconds?
    """

    m = re.search(pattern, text, flags=re.IGNORECASE | re.VERBOSE)
    assert m is not None

    days, hours, minutes, seconds = map(float, m.groups())
    runtime_seconds = days * 24 * 3600 + hours * 3600 + minutes * 60 + seconds

    print(f"runtime was: {runtime_seconds} s")
    print(f"event rate was: {event_rate} event/s")

    return runtime_seconds, event_rate


def _benchmark(macro, gdml_file, capfd):
    from remage import remage_run

    remage_run([m.strip() for m in macro.split("\n")], gdml_files=str(gdml_file))
    # remage sends to stderr
    stderr = capfd.readouterr().err

    return _extract_stats(stderr)


def test_performance(gdml_file, capfd):
    macro = """
    /RMG/Geometry/GDMLDisableOverlapCheck

    /run/initialize

    /RMG/Generator/Select GPS
    /gps/particle geantino
    /gps/ang/type iso

    /run/beamOn 100000
    """

    runtime, event_rate = _benchmark(macro, gdml_file, capfd)

    assert runtime > 1
    assert event_rate > 1_000

    macro = """
    /RMG/Geometry/GDMLDisableOverlapCheck

    /run/initialize

    /RMG/Generator/Select GPS
    /gps/particle geantino
    /gps/ang/type iso

    /RMG/Generator/Confine Volume
    /RMG/Generator/Confinement/Physical/AddVolume V.*

    /run/beamOn 50000
    """

    runtime, event_rate = _benchmark(macro, gdml_file, capfd)

    assert runtime > 1
    assert event_rate > 1_000


def test_microshroud_performance_impact(tmp_path, capfd):
    """Compare the event rate with and without microshrouds, for geantinos started in the detectors."""
    from pygeoml200 import core

    logging.getLogger("pyg4ometry").setLevel(logging.ERROR)
    macro = """
    /RMG/Geometry/GDMLDisableOverlapCheck

    /run/initialize

    /RMG/Generator/Select GPS
    /gps/particle geantino
    /gps/ang/type iso

    /RMG/Generator/Confine Volume
    /RMG/Generator/Confinement/Physical/AddVolume V.*

    /run/beamOn 50000
    """

    event_rates = {}
    for name, config in {"none": {}, "microshroud": microshroud_cfg}.items():
        gdml_file = tmp_path / f"l200-{name}.gdml"
        pygeomtools.write_pygeom(core.construct(config=config, public_geometry=public_geom), gdml_file)
        _, event_rates[name] = _benchmark(macro, gdml_file, capfd)

    # measured: a ratio of 0.99 ± 0.02 (full cfg09 geometry), the threshold leaves room for noise.
    assert event_rates["microshroud"] > 0.8 * event_rates["none"]


def test_overlaps(gdml_file_for_overlap_check, request, capfd):
    from remage import remage_run

    macro = [
        "/RMG/Geometry/RegisterDetectorsFromGDML Germanium",
        "/RMG/Geometry/RegisterDetectorsFromGDML Scintillator",
        "/RMG/Geometry/RegisterDetectorsFromGDML Optical",
        "/run/initialize",
    ]

    ec, _ = remage_run(macro, gdml_files=str(gdml_file_for_overlap_check), raise_on_error=False)
    check_remage_output(request, capfd, ec, ok_codes=(0,))


def test_surface_overlaps(gdml_file_for_surface_check, request, capfd):
    from remage import remage_run

    macro = [
        "/RMG/Output/ActivateOutputScheme GeometryCheck",
        "/run/initialize",
        "/RMG/Generator/Confine Volume",
        "/RMG/Generator/Confinement/SampleOnSurface",
        "/RMG/Generator/Confinement/FirstSamplingVolume Geometrical",
        "/RMG/Generator/Confinement/Geometrical/AddSolid Box",
        "/RMG/Generator/Confinement/Geometrical/CenterPositionX 0 m",
        "/RMG/Generator/Confinement/Geometrical/CenterPositionY 0 m",
        "/RMG/Generator/Confinement/Geometrical/CenterPositionZ 0 m",
        "/RMG/Generator/Confinement/Geometrical/Box/XLength 10 m",
        "/RMG/Generator/Confinement/Geometrical/Box/YLength 10 m",
        "/RMG/Generator/Confinement/Geometrical/Box/ZLength 10 m",
        "/RMG/Generator/Select GPS",
        "/gps/particle     geantino",
        "/gps/energy       1 MeV",
        "/gps/ang/type     iso",
        "/run/beamOn       100000",
    ]

    # exit code 2: remage warnings only, the geantino check reports errors
    ec, _ = remage_run(macro, gdml_files=str(gdml_file_for_surface_check), raise_on_error=False)
    check_remage_output(request, capfd, ec, ok_codes=(0, 2))
