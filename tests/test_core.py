from __future__ import annotations

import os
from collections import Counter

import numpy as np
import pytest
from pyg4ometry import gdml
from pygeomtools import detectors, write_pygeom

public_geom = os.getenv("LEGEND_METADATA", "") == ""


def test_import_legacy():
    with pytest.deprecated_call():
        import l200geom  # noqa: F401


def test_import():
    import pygeoml200  # noqa: F401


@pytest.fixture(scope="session")
def conctruct_fiber_variants():
    from pygeoml200 import core

    assemblies = core.DEFINED_ASSEMBLIES
    reg_detailed = core.construct(assemblies, use_detailed_fiber_model=True, public_geometry=public_geom)
    reg_segmented = core.construct(assemblies, use_detailed_fiber_model=False, public_geometry=public_geom)

    return reg_detailed, reg_segmented


def test_construct(tmp_path, conctruct_fiber_variants):
    # do nothing here, we just want to test the fixture.
    _reg_detailed, _reg_segmented = conctruct_fiber_variants


@pytest.mark.xfail(
    public_geom,
    reason="public geometry has different detector count",
    raises=AssertionError,
)
def test_detector_count(tmp_path, conctruct_fiber_variants):
    reg_detailed, reg_segmented = conctruct_fiber_variants

    # verify that we get the expected channel counts.
    ch_count = Counter([d.detector_type for f, d in detectors.walk_detectors(reg_detailed)])
    assert ch_count["optical"] == 2 * 9 + 20 * (1 + 81) + 53  # 2*IB + OB*(top+bottom) + 53 PMTs
    assert ch_count["germanium"] == 101  # from channelmap @ 20230311T235840Z
    det_file_detailed = tmp_path / "det-detailed.mac"
    detectors.generate_detector_macro(reg_detailed, det_file_detailed)

    # verify that we get the expected channel counts.
    ch_count = Counter([d.detector_type for f, d in detectors.walk_detectors(reg_segmented)])
    assert ch_count["optical"] == 2 * (9 + 20) + 53  # 2*(IB+OB) + 53 PMTs
    assert ch_count["germanium"] == 101  # from channelmap @ 20230311T235840Z
    det_file_segmented = tmp_path / "det-segmented.mac"
    detectors.generate_detector_macro(reg_segmented, det_file_segmented)


def test_read_back(tmp_path, conctruct_fiber_variants):
    _, reg_segmented = conctruct_fiber_variants

    # write a GDML file.
    gdml_file_detailed = tmp_path / "segmented.gdml"
    write_pygeom(reg_segmented, gdml_file_detailed)

    # try to read it back and check detector info.
    reader = gdml.Reader(gdml_file_detailed)
    reg = reader.getRegistry()
    ch_count = Counter([d.detector_type for d in detectors.get_all_sensvols(reg).values()])
    assert (
        ch_count["germanium"] > 90
    )  # the number of germanium detectors is not constant (public/private geometry).
    assert ch_count["optical"] == 2 * (9 + 20) + 53  # 2*(IB+OB) + 53 PMTs


def _fnv1a_name_hash(name: str | bytes, fold: bool) -> int:
    """FNV-1a name hash, as used by remage for process and volume names.

    Copied from ``remage.utils.fnv1a_name_hash`` (remage is not available in the CI). This
    has to be kept in sync with the hash used by remage for volume names in output tables.

    With ``fold=False``, the full 32-bit hash is returned, cast to a signed 32-bit integer
    (as stored in the remage output); otherwise it is xor-folded down to 16 bit.
    """
    bs = name.encode("utf-8") if isinstance(name, str) else name

    hash_value = 0x811C9DC5
    for b in bs:
        hash_value ^= b
        hash_value = (hash_value * 0x01000193) & 0xFFFFFFFF

    if not fold:
        return hash_value - (1 << 32) if hash_value & 0x80000000 else hash_value
    # xor-fold down to 16 bit.
    return (hash_value >> 16) ^ (hash_value & 0xFFFF)


def test_volume_name_hashes_unique(conctruct_fiber_variants):
    for reg in conctruct_fiber_variants:
        hashes: dict[int, list[str]] = {}
        for name in reg.physicalVolumeDict:
            hashes.setdefault(_fnv1a_name_hash(name, fold=False), []).append(name)

        collisions = {f"{h & 0xFFFFFFFF:#010x}": names for h, names in hashes.items() if len(names) > 1}
        assert not collisions, f"FNV-1a hash collisions between volume names: {collisions}"


def test_material_store():
    # replacing material properties is _not_ a core functionality of this package, but
    # we have to make sure that replaced material properties from the optics package are
    # propagated correctly to the generated GDML files.

    from pygeomoptics import store
    from pygeomoptics.fibers import fiber_core_refractive_index

    from pygeoml200 import core

    # test that replaced material properties are reflected in the GDML.
    fiber_core_refractive_index.replace_implementation(lambda: 1234)
    reg = core.construct(
        use_detailed_fiber_model=False,
        assemblies=["fibers"],
        public_geometry=public_geom,
    )
    rindex = reg.defineDict["ps_fibers_RINDEX"].eval()
    assert np.all(rindex[:, 1] == [1234, 1234])

    # test that after the reset, the created GDML contains the original values again.
    store.reset_all_to_original()
    reg = core.construct(
        use_detailed_fiber_model=False,
        assemblies=["fibers"],
        public_geometry=public_geom,
    )
    rindex = reg.defineDict["ps_fibers_RINDEX"].eval()
    assert np.all(rindex[:, 1] == [1.6, 1.6])


def test_material_store_cli(change_dir, tmp_path):
    # replacing material properties is _not_ a core functionality of this package, but
    # we have to make sure that replaced material properties from the optics package are
    # propagated correctly to the generated GDML files.

    from pygeomoptics import store

    from pygeoml200 import cli

    output_file = tmp_path / "matstore.gdml"

    assert not output_file.exists()
    cli.dump_gdml_cli(
        [
            "--pygeom-optics-plugin",
            "test_cfg/matprop_change.py",
            "--assemblies=wlsr",
            str(output_file),
            "--public-geom",
        ]
    )
    assert output_file.exists()

    # test that replaced material properties are reflected in the GDML.
    reader = gdml.Reader(output_file)
    reg = reader.getRegistry()
    rindex = reg.defineDict["tpb_on_tetratex_RINDEX"].eval()
    assert np.all(rindex[:, 1] == [1234, 1234])

    # this is not a real CLI invocation, so we need to reset the store for the next tests.
    store.reset_all_to_original()


@pytest.fixture
def change_dir(request, monkeypatch):
    monkeypatch.chdir(request.path.parent)


def test_special(change_dir, tmp_path):
    from pygeoml200 import cli

    output_file = tmp_path / "special.gdml"

    assert not output_file.exists()
    cli.dump_gdml_cli(["--config", "test_cfg/cfg_central.yaml", str(output_file), "--public-geom"])
    assert output_file.exists()

    # try to read it back and check detector info.
    reader = gdml.Reader(output_file)
    reg = reader.getRegistry()
    ch_count = Counter([d.detector_type for d in detectors.get_all_sensvols(reg).values()])
    assert ch_count["germanium"] == 0  # no germanium in channelmap.
    assert ch_count["optical"] == 2 * 9 + 20 * (1 + 81)  # 2*IB + OB*(top+bottom)

    # we should have only short hangers and wrapped counterweights. string 2 has no detectors and is not
    # marked as empty, so it gets a short hanger too.
    assert "counterweight_wrapped" in reg.solidDict
    assert "hpge_string_support_hanger_copper_short" in reg.logicalVolumeDict
    assert "hpge_string_support_hanger_copper" not in reg.logicalVolumeDict
    hangers = [
        name for name in reg.physicalVolumeDict if name.startswith("hpge_string_support_hanger_copper_string")
    ]
    assert len(hangers) == 12


def test_coordinates():
    from revertex.utils import _get_position

    from pygeoml200 import core

    reg_normal = core.construct(
        use_detailed_fiber_model=False,
        assemblies=[],
        public_geometry=True,
    )
    reg_water = core.construct(
        use_detailed_fiber_model=False,
        assemblies=["watertank"],
        public_geometry=True,
    )

    pos_normal = _get_position("liquid_argon", reg_normal)
    pos_water = _get_position("liquid_argon", reg_water)

    # check that we still have the expected global coordinates.
    # if we change the values here, we need to inform the users
    # and change the docs.
    assert np.all(pos_normal == [0, 0, 0])
    assert np.allclose(pos_water, [0, 0, 0])
    assert np.all(pos_normal[:2] == pos_water[:2])


def test_public_geom():
    from pygeoml200 import core

    _reg = core.construct(public_geometry=True)
