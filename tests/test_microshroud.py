from __future__ import annotations

import os

import jsonschema
import pytest
import yaml

public_geom = os.getenv("LEGEND_METADATA", "") == ""

PREFIX = "hpge_assembly_microshroud_pen_"


def _construct(**config):
    from pygeoml200 import core

    return core.construct(assemblies=["strings"], config=config, public_geometry=public_geom)


@pytest.fixture(scope="module")
def regs():
    return _construct(), _construct(hpge_microshrouds={"detectors": "all"})


def _germanium_names(reg):
    return [
        name
        for name, pv in reg.physicalVolumeDict.items()
        if (d := pv.get_pygeom_active_detector()) is not None and d.detector_type == "germanium"
    ]


def test_microshroud_volumes(regs):
    reg_none, reg_ms = regs
    assert not any(name.startswith(PREFIX) for name in reg_none.physicalVolumeDict)

    for det in _germanium_names(reg_ms):
        pieces = [name for name in reg_ms.physicalVolumeDict if name.startswith(f"{PREFIX}{det}_")]
        if det.startswith("P"):
            assert pieces == []
            continue
        for piece in ("bottom", "wall_low", "wall", "top"):
            assert any(name.removeprefix(f"{PREFIX}{det}_").startswith(piece) for name in pieces)
        for name in pieces:
            pv = reg_ms.physicalVolumeDict[name]
            assert pv.logicalVolume.material.name == "pen"
            info = pv.get_pygeom_active_detector()
            assert info.detector_type == "scintillator"
            assert info.uid == 10030
            assert info.ntuple_name == "pen_microshroud"
            assert f"bsurface_lar_pen_{name}" in reg_ms.surfaceDict


def test_microshroud_does_not_move_parts(regs):
    reg_none, reg_ms = regs
    common = set(reg_none.physicalVolumeDict) & set(reg_ms.physicalVolumeDict)
    assert set(reg_none.physicalVolumeDict) <= common
    for name in common:
        pos_none = reg_none.physicalVolumeDict[name].position.eval()
        pos_ms = reg_ms.physicalVolumeDict[name].position.eval()
        assert pos_none == pytest.approx(pos_ms), name


def test_microshroud_bottom_below_detector(regs):
    _, reg_ms = regs
    for det in _germanium_names(reg_ms):
        if det.startswith("P"):
            continue
        z_det = reg_ms.physicalVolumeDict[det].position.eval()[2]
        z_plate = reg_ms.physicalVolumeDict[f"hpge_assembly_plate_pen_{det}"].position.eval()[2]
        for name, pv in reg_ms.physicalVolumeDict.items():
            if name.startswith(f"{PREFIX}{det}_bottom"):
                assert z_plate < pv.position.eval()[2] < z_det


def test_microshroud_selected_detectors():
    reg_none = _construct()
    dets = sorted(d for d in _germanium_names(reg_none) if not d.startswith("P"))[:2]
    reg = _construct(hpge_microshrouds={"detectors": dets, "gap_in_mm": 1, "uid": 10031})
    with_ms = {n.removeprefix(PREFIX).split("_")[0] for n in reg.physicalVolumeDict if n.startswith(PREFIX)}
    assert with_ms == set(dets)
    pv = next(pv for n, pv in reg.physicalVolumeDict.items() if n.startswith(PREFIX))
    assert pv.get_pygeom_active_detector().uid == 10031


@pytest.mark.parametrize(
    ("cfg", "error"),
    [
        ({"detectors": ["X00000A"]}, ValueError),
        ({"detectors": "some"}, ValueError),
        ({}, ValueError),
        ({"detectors": "all", "gap": 2}, ValueError),
        ({"detectors": "all", "thickness_in_mm": 30}, ValueError),
        ({"detectors": "all", "gap_in_mm": 0.05}, ValueError),
        ({"detectors": "all", "top_gap_in_mm": 0.01}, ValueError),
    ],
)
def test_microshroud_invalid(cfg, error):
    with pytest.raises(error):
        _construct(hpge_microshrouds=cfg)


def test_microshroud_top_gap_reduced(caplog):
    # no detector unit has 100 mm above the detector: every top gap is reduced to the space available
    reg = _construct(hpge_microshrouds={"detectors": "all", "top_gap_in_mm": 100})
    assert any(name.startswith(PREFIX) for name in reg.physicalVolumeDict)
    assert any(
        "microshroud top gap of" in r.getMessage() and "reduced" in r.getMessage() for r in caplog.records
    )


@pytest.mark.skipif(
    not public_geom, reason="the space around the detectors is specific to the public geometry"
)
def test_microshroud_no_room_above():
    # in the public geometry, B00032D has 7.1 mm beside it but only 3.14 mm above it: a 3.1 mm film fits
    # beside the detector, but not above it.
    with pytest.raises(ValueError, match="no space for a microshroud top face above B00032D"):
        _construct(hpge_microshrouds={"detectors": ["B00032D"], "thickness_in_mm": 3.1})


def test_microshroud_ppc():
    ppcs = [d for d in _germanium_names(_construct()) if d.startswith("P")]
    if not ppcs:
        pytest.skip("no PPC detectors in this geometry")
    with pytest.raises(NotImplementedError):
        _construct(hpge_microshrouds={"detectors": ppcs[:1]})


def test_microshroud_cli(tmp_path):
    from pygeoml200 import cli

    output_file = tmp_path / "microshroud.gdml"
    cfg_file = tmp_path / "cfg.yaml"
    pub = ["--public-geom"] if public_geom else []

    cfg_file.write_text(yaml.safe_dump({"hpge_microshrouds": {"detectors": "all", "gap": 2}}))
    with pytest.raises(jsonschema.ValidationError):
        cli.dump_gdml_cli(["--config", str(cfg_file), "--assemblies", "strings", *pub, str(output_file)])

    cfg_file.write_text(yaml.safe_dump({"hpge_microshrouds": {"detectors": "all", "top_gap_in_mm": 1.5}}))
    cli.dump_gdml_cli(["--config", str(cfg_file), "--assemblies", "strings", *pub, str(output_file)])
    assert PREFIX in output_file.read_text()
