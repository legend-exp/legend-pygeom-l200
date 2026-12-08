from __future__ import annotations

import copy
import logging
import math
from dataclasses import dataclass

import numpy as np
from dbetto import AttrsDict, TextDB
from pyg4ometry import geant4
from pyg4ometry.transformation import tbxyz2matrix
from pygeomhpges import make_hpge
from pygeomtools import RemageDetectorInfo
from scipy.spatial.transform import Rotation

from . import core, materials, top
from .metadata import fixup_enrichment
from .utils import _read_model, place_disjoint_union

log = logging.getLogger(__name__)


def place_hpge_strings(hpge_metadata: TextDB, b: core.InstrumentationData) -> None:
    """Construct LEGEND-200 HPGe strings."""
    # derive the strings from the channelmap.
    mass_total = 0
    ch_map = b.channelmap.map("system", unique=False).get("geds", {}).values()
    strings_to_build: dict[int, dict] = {}
    microshrouds = _resolve_microshrouds(
        b.runtime_config.get("hpge_microshrouds"), [ch_meta.name for ch_meta in ch_map]
    )

    for ch_meta in ch_map:
        # ch_meta might be a full channelmap entry, i.e. containing the merged hardware meta from
        # lmeta.channelmap(), or a shallow dict with only channel data. So combine them with the hardware
        # data again.
        hpge_meta = hpge_metadata[ch_meta.name]
        assert hpge_meta.name == ch_meta.name
        full_meta = copy.deepcopy(ch_meta | hpge_meta)

        fixup_enrichment(full_meta, hpge_meta.name)

        hpge_string_id = ch_meta.location.string
        hpge_unit_id_in_string = ch_meta.location.position

        if hpge_string_id not in strings_to_build:
            strings_to_build[hpge_string_id] = {}

        hpge_extra_meta = b.special_metadata.hpges[hpge_meta.name]

        log.debug("Building %s", hpge_meta.name)

        hpge = make_hpge(full_meta, b.registry, b.runtime_config.get("allow_cylindrical_asymmetry", True))
        strings_to_build[hpge_string_id][hpge_unit_id_in_string] = HPGeDetUnit(
            hpge_meta.name,
            hpge_meta.production.manufacturer,
            ch_meta.daq.rawid,
            hpge,
            hpge_meta.geometry.height_in_mm,
            hpge_meta.geometry.radius_in_mm,
            hpge_extra_meta["baseplate"],
            hpge_extra_meta["rodlength_in_mm"],
            # convert the "warm" length of the rod to the (shorter) length in the cooled down state.
            hpge_extra_meta["rodlength_in_mm"] * 0.997,
            hpge_extra_meta.get("has_top_insulators", False),
            microshrouds.get(hpge_meta.name),
            full_meta,
        )
        mass_total += hpge.mass.to("kg").m

    log.info("Total HPGe mass %.2f kg", mass_total)

    # every string position has a holder. a string without detectors that is not marked as empty gets
    # the short hanger of an empty string.
    for string_id, string_meta in b.special_metadata.hpge_string.items():
        if string_id in strings_to_build:
            if string_meta.get("empty_string_content") is not None:
                msg = f"string {string_id} has empty_string_content and detectors"
                raise RuntimeError(msg)
            continue
        _place_empty_string(string_id, b)

    # add electronics boards to the strings: solid copper slabs below the top plate.
    # HV boards: 85 radial x 8 tangential x 80 high
    hv_board_height = 80
    hv_board = geant4.solid.Box("hpge_string_hv_board_copper", 85, 8, hv_board_height, b.registry)
    hv_board = geant4.LogicalVolume(
        hv_board, b.materials.metal_copper, "hpge_string_hv_board_copper", b.registry
    )
    hv_board.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)

    # the board touches the hanger rod, which extends 2 + 2 sqrt(3) from the string axis towards the board
    # in this z range.
    hv_offset = 2 + 2 * math.sqrt(3) + 8 / 2 + 1e-6  # the extra 1e-6 avoids a shared surface.
    hv_board_top = b.top_plate_z_pos - 104.47  # from CAD
    hv_angles = {}
    for string_id, string_meta in b.special_metadata.hpge_string.items():
        angle = math.pi * string_meta.angle_in_deg / 180
        hv_angles[string_id] = angle - math.atan2(hv_offset, string_meta.radius_in_mm)
        # the tangential unit vector points towards smaller angles.
        radial = np.array([math.cos(angle), -math.sin(angle)])
        tangential = np.array([math.sin(angle), math.cos(angle)])
        x_pos, y_pos = string_meta.radius_in_mm * radial + hv_offset * tangential
        # the rotation acts on the mother frame. it turns the board length to the radial direction.
        geant4.PhysicalVolume(
            [0, 0, angle],
            [x_pos, y_pos, hv_board_top - hv_board_height / 2],
            hv_board,
            f"hpge_string_hv_board_copper_string{string_id}",
            b.mother_lv,
            b.registry,
        )

    # CC4 boards: 100 radial x 25 tangential x 62.5 high. they hang from the top plate, halfway between
    # the HV boards of neighbouring strings, with the outer end at r = 282. the extra 1e-6 avoids a
    # surface shared with the top plate.
    z_top = b.top_plate_z_pos - top.TOP_PLATE_THICKNESS - 1e-6
    cc4_board = geant4.solid.Box("hpge_string_cc4_board_copper", 100, 25, 62.5, b.registry)
    cc4_board = geant4.LogicalVolume(
        cc4_board, b.materials.metal_copper, "hpge_string_cc4_board_copper", b.registry
    )
    cc4_board.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    order = sorted(hv_angles, key=lambda s: hv_angles[s] % (2 * math.pi))
    for s1, s2 in zip(order, order[1:] + order[:1], strict=True):
        angle = hv_angles[s1] + ((hv_angles[s2] - hv_angles[s1]) % (2 * math.pi)) / 2
        geant4.PhysicalVolume(
            [0, 0, angle],
            [(282 - 100 / 2) * math.cos(angle), -(282 - 100 / 2) * math.sin(angle), z_top - 62.5 / 2],
            cc4_board,
            f"hpge_string_cc4_board_copper_string{s1}_{s2}",
            b.mother_lv,
            b.registry,
        )

    # now, build all strings with detectors. the cables run up to 1 mm below the boards.
    cable_z_end = {"signal": z_top - 62.5 - 1, "hv": hv_board_top - hv_board_height - 1}
    for string_id, string in strings_to_build.items():
        _place_hpge_string(string_id, string, b, cable_z_end)


@dataclass
class HPGeDetUnit:
    name: str
    manufacturer: str
    rawid: int
    lv: geant4.LogicalVolume
    height: float
    radius: float
    baseplate: str
    rodlength: float
    rodlength_cold: float
    has_top_insulators: bool
    microshroud: AttrsDict | None
    meta: AttrsDict


def _place_front_end_and_insulators(
    det_unit: HPGeDetUnit,
    string_info: AttrsDict,
    b: core.InstrumentationData,
    z_pos: dict,
    thickness: dict,
    parts_origin: dict,
):
    string_rot_v = np.array([np.sin(string_info.rot), np.cos(string_info.rot)])
    string_pos_v = np.array([string_info.x, string_info.y])

    cu_pin = _get_cu_pin(thickness["cu_pin"], b)
    phbr_washer = _get_phbr_washer(thickness["washer"], b)
    phbr_spring = _get_phbr_spring(b)

    # add cable and clamp; the cable carries this and all lower detectors, the top one up to the CC4 board.
    n_cables = string_info.n_units + 1 - det_unit.meta.location.position
    is_top = n_cables == string_info.n_units
    # the top bundles pass the bottom plate of the minishroud lid, so they stay inside the lid wall.
    lid = string_info.cable_lid if is_top else None
    r_max = string_info.cable_r_max if lid is None else min(string_info.cable_r_max, lid[2])
    angle_signal = math.pi * 1 / 2.0 - string_info.rot
    d_cable = _signal_cable_distance(parts_origin["signal"])
    d_line = d_cable + SIGNAL_CABLE_LINE_X
    bundle = _cable_bundle_size(n_cables, thickness["cable"], d_line, r_max)
    z_end = z_pos["clamp"] + CABLE_BEND_R + det_unit.rodlength_cold - 1
    if is_top:
        z_end = string_info.cable_z_end.signal if lid is None else lid[0] - 0.001
    signal_cable_lvs, signal_cable_tras = _get_signal_cable(
        f"cable_signal_{det_unit.name}", thickness["cable"], bundle, z_end - z_pos["clamp"], b
    )
    if lid is not None:
        _place_cable_above_lid(
            "signal",
            string_rot_v,
            d_line,
            bundle,
            lid[1] + 0.001,
            string_info.cable_z_end.signal,
            string_info,
            b,
        )
    signal_clamp, signal_lmfe, signal_holes = _get_signal_clamp_and_lmfe(thickness["clamp"], b)
    signal_clamp.pygeom_color_rgba = (0.64, 0.54, 0.31, 1)
    signal_lmfe.pygeom_color_rgba = (0.64, 0.54, 0.31, 0.5)

    x_clamp, y_clamp = string_pos_v + parts_origin["signal"] * string_rot_v
    x_cable, y_cable = string_pos_v + d_cable * string_rot_v
    x_spring, y_spring = string_pos_v + (parts_origin["signal"] - (13 - 7.5) / 2) * string_rot_v
    lmfe_origin = parts_origin["signal"] + (7.5 + 16 + 0.1) / 2
    x_lmfe, y_lmfe = string_pos_v + lmfe_origin * string_rot_v

    place_disjoint_union(
        f"hpge_cable_signal_{det_unit.name}",
        signal_cable_lvs,
        signal_cable_tras,
        b.mother_lv,
        b.registry,
        rotation=[math.pi, 0, angle_signal],
        position=[x_cable, y_cable, z_pos["clamp"]],
    )
    geant4.PhysicalVolume(
        [math.pi, 0, angle_signal],
        [x_clamp, y_clamp, z_pos["clamp"]],
        signal_clamp,
        f"hpge_assembly_clamp_signal_ultem_{det_unit.name}",
        b.mother_lv,
        b.registry,
    )
    geant4.PhysicalVolume(
        [math.pi, 0, angle_signal],
        [x_lmfe, y_lmfe, z_pos["clamp"]],
        signal_lmfe,
        f"hpge_assembly_lmfe_{det_unit.name}",
        b.mother_lv,
        b.registry,
    )
    geant4.PhysicalVolume(
        [math.pi, 0, angle_signal],
        [x_spring, y_spring, z_pos["clamp"]],
        phbr_spring,
        f"hpge_assembly_spring_signal_phbr_{det_unit.name}",
        b.mother_lv,
        b.registry,
    )

    def place_clamp_details(
        r0: float, name: str, holes, z_clamp: float, *, sign: int = 1, z_sign: int = 1, rot_v=string_rot_v
    ):
        rot_v_perp = np.cross([*rot_v, 0], [0, 0, 1])[0:2]
        for hole_idx, hole in enumerate(holes):
            x_hole, y_hole = string_pos_v + sign * (r0 + hole[0]) * rot_v + hole[1] * rot_v_perp
            pin_outside = thickness["cu_pin"] - thickness["pen"] - thickness["clamp"]
            geant4.PhysicalVolume(
                [0, 0, 0],
                [x_hole, y_hole, z_clamp + z_sign * thickness["pen"] / 2 - z_sign * pin_outside / 2],
                cu_pin,
                f"hpge_assembly_clamp_{name}_pin_copper_{det_unit.name}_{hole_idx}",
                b.mother_lv,
                b.registry,
            )
            delta_z_washer = (thickness["clamp"] + thickness["washer"]) / 2 + thickness["safety"]
            geant4.PhysicalVolume(
                [0, 0, 0],
                [x_hole, y_hole, z_clamp - z_sign * delta_z_washer],
                phbr_washer,
                f"hpge_assembly_washer_{name}_phbr_{det_unit.name}_{hole_idx}",
                b.mother_lv,
                b.registry,
            )

    place_clamp_details(parts_origin["signal"], "signal", signal_holes, z_pos["clamp"])

    hv_clamp, hv_holes = _get_hv_clamp(thickness["clamp"], b)
    hv_clamp.pygeom_color_rgba = (0.64, 0.54, 0.31, 1)

    angle_hv = math.pi / 2 + string_info.rot
    hv_rot_v = string_rot_v
    hv_washer_z_sign = 1
    if det_unit.name.startswith("P"):
        hv_rot_offset = -math.pi * 1 / 3
        angle_hv += hv_rot_offset
        hv_rot_v = np.array(
            [
                np.sin(string_info.rot + hv_rot_offset),
                np.cos(string_info.rot + hv_rot_offset),
            ]
        )
        hv_washer_z_sign = -1
    hv_z_pos = z_pos["clamp" if not det_unit.name.startswith("P") else "clamp_top"]

    x_clamp, y_clamp = string_pos_v - parts_origin["hv"] * hv_rot_v
    d_cable = _hv_cable_distance(parts_origin["hv"])
    x_cable, y_cable = string_pos_v - d_cable * hv_rot_v
    x_spring, y_spring = string_pos_v - (parts_origin["hv"] - 3 + 2e-9) * hv_rot_v

    # the HV cable, as the signal cable; on the topmost detector it runs up to the HV board.
    d_line = d_cable + HV_CABLE_LINE_X
    bundle = _cable_bundle_size(n_cables, thickness["cable"], d_line, r_max)
    z_end = z_pos["clamp"] + CABLE_BEND_R + det_unit.rodlength_cold - 1
    if is_top:
        z_end = string_info.cable_z_end.hv if lid is None else lid[0] - 0.001
    ppc = None
    if det_unit.name.startswith("P"):
        # PPC top contact: the vertical part runs on the line of the other HV cables (direction in cable frame).
        line_dir = (tbxyz2matrix([0, 0, angle_hv]) @ [*-string_rot_v, 0])[:2]
        below = _cable_bundle_size(n_cables - 1, thickness["cable"], d_line, r_max) if n_cables > 1 else None
        ppc = (
            -d_cable,
            math.atan2(line_dir[1], line_dir[0]),
            z_pos["clamp"] + CABLE_BEND_R - hv_z_pos,
            below,
        )
    hv_cable_lvs, hv_cable_tras = _get_hv_cable(
        f"cable_hv_{det_unit.name}", thickness["cable"], bundle, z_end - hv_z_pos, b, ppc
    )
    if lid is not None:
        _place_cable_above_lid(
            "hv", -string_rot_v, d_line, bundle, lid[1] + 0.001, string_info.cable_z_end.hv, string_info, b
        )

    place_disjoint_union(
        f"hpge_cable_hv_{det_unit.name}",
        hv_cable_lvs,
        hv_cable_tras,
        b.mother_lv,
        b.registry,
        rotation=[0, 0, angle_hv],
        position=[x_cable, y_cable, hv_z_pos],
    )
    geant4.PhysicalVolume(
        [0, 0, angle_hv],
        [x_clamp, y_clamp, hv_z_pos],
        hv_clamp,
        f"hpge_assembly_clamp_hv_ultem_{det_unit.name}",
        b.mother_lv,
        b.registry,
    )
    geant4.PhysicalVolume(
        [0, 0, angle_hv],
        [x_spring, y_spring, hv_z_pos],
        phbr_spring,
        f"hpge_assembly_spring_hv_phbr{det_unit.name}",
        b.mother_lv,
        b.registry,
    )

    place_clamp_details(
        parts_origin["hv"], "hv", hv_holes, hv_z_pos, sign=-1, z_sign=hv_washer_z_sign, rot_v=hv_rot_v
    )

    # this is a heuristic to get the value of "dimension A"; in reality this is a step function.
    insulator_top_length = string_info.meta.rod_radius_in_mm - det_unit.radius + 1.5

    weldment = _get_weldment(thickness["weldment"], b)
    insulator = _get_insulator(thickness["insulator"], insulator_top_length, b)

    for i in range(3):
        copper_rod_th = np.deg2rad(-30 - i * 120)
        pieces_th = string_info.rot + np.deg2rad(-(i + 1) * 120)
        delta_weldment = (
            (string_info.meta.rod_radius_in_mm - 7)
            * string_info.rot_m
            @ np.array([np.cos(copper_rod_th), np.sin(copper_rod_th)])
        )
        delta_insulator = (
            (string_info.meta.rod_radius_in_mm - (INSULATOR_LENGTH / 2.0 - INSULATOR_HOLE_OFFSET))
            * string_info.rot_m
            @ np.array([np.cos(copper_rod_th), np.sin(copper_rod_th)])
        )
        geant4.PhysicalVolume(
            [0, 0, pieces_th],
            [
                string_info.x + delta_weldment[0],
                string_info.y + delta_weldment[1],
                z_pos["weldment"],
            ],
            weldment,
            f"hpge_string_support_weldment_copper_string{string_info.id}_{det_unit.name}_{i}",
            b.mother_lv,
            b.registry,
        )
        geant4.PhysicalVolume(
            [0, 0, pieces_th],
            [
                string_info.x + delta_insulator[0],
                string_info.y + delta_insulator[1],
                z_pos["insulator"],
            ],
            insulator,
            f"hpge_assembly_insulator_ultem_{det_unit.name}_{i}",
            b.mother_lv,
            b.registry,
        )
        if det_unit.has_top_insulators:
            assert det_unit.name.startswith("V")
            insulator_top_rot = Rotation.from_euler("XZ", [-np.pi, pieces_th]).as_euler("xyz")
            geant4.PhysicalVolume(
                list(insulator_top_rot),
                [
                    string_info.x + delta_insulator[0],
                    string_info.y + delta_insulator[1],
                    z_pos["insulator_top"],
                ],
                insulator,
                f"hpge_assembly_insulator_ultem_{det_unit.name}_{i + 3}",
                b.mother_lv,
                b.registry,
            )


def _hpge_unit_get_z(bottom: float, det_unit: HPGeDetUnit) -> tuple[dict, dict]:
    t = {
        "pen": 1.5,  # mm
        "cable": 0.076,  # mm
        "clamp": 3.7,  # mm, but no constant thickness (HV +0.5 mm)
        "weldment": 1.5,  # mm flap thickness
        "insulator": 2.4,  # mm flap thickness
        "washer": 0.3,  # PhBr washers
        "cu_pin": 7.8,
    }

    # TODO: the large PEN plate model has an unexpected rib at one of the spots for the insulator,
    # so the real spacing cannot be used yet in the model.
    # the mirrored medium_ortec plate would also require a special treatment.
    insulator_spacer = t["insulator"]  # - 0.3

    # - notes for those comparing this to MaGe (those offsets are not from there, but from the
    #   CAD model): the detector unit (DU)-local z coordinates are inverted in comparison to
    #   the coordinates here, as well as to the string coordinates in MaGe.
    # - In MaGe, the end of the three support rods is at +11.1 mm, the PEN plate at +4 mm, the
    #   diode at -diodeHeight/2-0.025 mm, so that the crystal contact is at DU-z 0 mm.
    z_det = bottom + 3.7 + 1.3 + t["pen"] + insulator_spacer

    safety = 0.001  # 1 micro meter
    t["safety"] = safety
    # - note from CAD model: the distance between PEN plate top and detector bottom face varies
    #   a lot between different diodes (i.e. BEGe's/IC's all(?) use a single standard insulator
    #   type, and have a distance of 2.1 mm; for PPCs this varies between ca. 2.5 and 4 mm.)
    z = {
        "det": z_det,
        "insulator": z_det - t["insulator"] / 2.0 - safety,
        "pen": z_det - insulator_spacer - t["pen"] / 2.0 - safety * 2,
        "weldment": z_det - insulator_spacer - t["pen"] - t["weldment"] / 2.0 - safety * 3,
        "clamp": z_det - insulator_spacer - t["pen"] - t["clamp"] / 2.0 - safety * 4,
        "pen_top": z_det + det_unit.height + t["pen"] / 2 + safety,
        "insulator_top": z_det + det_unit.height + t["insulator"] / 2.0 + safety,
        "clamp_top": z_det + det_unit.height + t["pen"] + t["clamp"] / 2.0 + safety * 3,
    }
    return t, z


def _hpge_unit_pin_bottom(bottom: float, det_unit: HPGeDetUnit) -> float:
    """Lowest z of the copper pins below the front-end clamps of a (non-PPC) unit; the lowest part of it."""
    t, z = _hpge_unit_get_z(bottom, det_unit)
    pin_outside = t["cu_pin"] - t["pen"] - t["clamp"]
    return z["clamp"] + t["pen"] / 2 - pin_outside / 2 - t["cu_pin"] / 2


# positions from center of detector to center of volume center, by baseplate type.
# note for finding these values: the holes of the HV receptacle have 3 mm distance to the side,
# 4 mm for signal receptacle.
FE_INS_ORIGINS = {
    "small": {"signal": 8.8, "hv": 32.35},
    "medium": {"signal": 14.25, "hv": 37.5},
    "large": {"signal": 14.25, "hv": 37.5},
    "xlarge": {"signal": 17.3, "hv": 40.35},
}


def _place_hpge_unit(
    z_unit_bottom: float,
    det_unit: HPGeDetUnit,
    string_info: AttrsDict,
    b: core.InstrumentationData,
    z_ceiling: float,
):
    """Place a single HPGe detector unit. ``z_ceiling`` is the lowest z of the parts above this unit."""
    thicknesses, z_pos = _hpge_unit_get_z(z_unit_bottom, det_unit)

    det_pv = geant4.PhysicalVolume(
        [0, 0, 0],
        [string_info.x, string_info.y, z_pos["det"]],
        det_unit.lv,
        det_unit.name,
        b.mother_lv,
        b.registry,
    )
    det_pv.pygeom_active_detector = RemageDetectorInfo("germanium", det_unit.rawid, det_unit.meta)
    det_unit.lv.pygeom_color_rgba = (0.5, 0.5, 0.5, 1)

    # add germanium reflective surface.
    geant4.BorderSurface(
        "bsurface_lar_ge_" + det_pv.name,
        b.mother_pv,
        det_pv,
        b.materials.surfaces.to_germanium,
        b.registry,
    )

    baseplate = det_unit.baseplate
    pen_rot = [0, 0, string_info.rot]
    # a lot of Ortec detectors have modified medium plates.
    if det_unit.name.startswith("V") and det_unit.baseplate == "medium" and det_unit.manufacturer == "Ortec":
        # TODO: what is with "V01389A"?
        baseplate = "medium_ortec"
        # This rotation is not physical, but gets us closer to the real model of the PEN plates.
        # In the CAD model, most plates are mirrored, compared to reality (some are also correct in the
        # first place), i.e. how the plates in PGT were produced. So the STL mesh is also mirrored, so
        # flip it over.
        # note/TODO: this rotation should be replaced by a correct mesh, so that the counterbores are
        # on the correct side. This might be necessary to fit in other parts!
        pen_rot = Rotation.from_euler("XZ", [-np.pi, string_info.rot]).as_euler("xyz")
    pen_plate = _get_pen_plate(baseplate, b)

    if pen_plate is not None:
        pen_pv = geant4.PhysicalVolume(
            list(pen_rot),
            [string_info.x, string_info.y, z_pos["pen"]],
            pen_plate,
            f"hpge_assembly_plate_pen_{det_unit.name}",
            b.mother_lv,
            b.registry,
        )
        _add_pen_surfaces(pen_pv, b.mother_pv, b.materials, b.registry)

        pen_pv.set_pygeom_active_detector(
            RemageDetectorInfo("scintillator", 10010, {}, allow_uid_reuse=True, ntuple_name="pen")
        )

    # (Majorana) PPC detectors have a top PEN ring.
    if det_unit.name.startswith("P"):
        assert det_unit.baseplate == "small"
        pen_plate = _get_pen_plate("ppc_small", b)
        if pen_plate is not None:
            # this is a physical rotation (i.e. the model should be right, it is just rotated in the file).
            pen_top_rot = Rotation.from_euler("XZ", [-np.pi, string_info.rot + np.pi * 2 / 3]).as_euler("xyz")
            pen_pv = geant4.PhysicalVolume(
                list(pen_top_rot),
                [string_info.x, string_info.y, z_pos["pen_top"]],
                pen_plate,
                f"hpge_assembly_top_ring_pen_{det_unit.name}",
                b.mother_lv,
                b.registry,
            )
            _add_pen_surfaces(pen_pv, b.mother_pv, b.materials, b.registry)

            pen_pv.set_pygeom_active_detector(
                RemageDetectorInfo("scintillator", 10010, {}, allow_uid_reuse=True, ntuple_name="pen")
            )

    fe_ins_origins = FE_INS_ORIGINS[det_unit.baseplate]

    _place_front_end_and_insulators(det_unit, string_info, b, z_pos, thicknesses, fe_ins_origins)

    if det_unit.microshroud is not None:
        _place_microshroud(det_unit, string_info, z_pos, thicknesses, z_ceiling, b)


def _place_hpge_string(
    string_id: int,
    string_slots: dict[int, AttrsDict],
    b: core.InstrumentationData,
    cable_z_end: dict,
):
    """Place a single HPGe detector string (with at least one detector).

    This includes all PEN plates and the nylon shroud around the string. ``cable_z_end`` gives, for each
    cable type, the z (in mm, same frame as all volumes) where the cables end."""
    string_meta = b.special_metadata.hpge_string[string_id]

    angle_in_rad = math.pi * string_meta.angle_in_deg / 180
    x_pos = string_meta.radius_in_mm * math.cos(angle_in_rad)
    y_pos = -string_meta.radius_in_mm * math.sin(angle_in_rad)
    # rotation angle for anything in the string.
    string_rot = -np.pi + angle_in_rad
    string_rot_m = np.array(
        [[np.sin(string_rot), np.cos(string_rot)], [np.cos(string_rot), -np.sin(string_rot)]]
    )
    string_info = AttrsDict(
        {
            "rot": string_rot,
            "rot_m": string_rot_m,
            "meta": string_meta,
            "x": x_pos,
            "y": y_pos,
            "id": string_id,
        }
    )

    # offset the height of the string by the length of the string support rod.
    # z0_string is the upper z coordinate of the topmost detector unit.
    # TODO: real measurements (slides of M. Bush on 2024-07-08) show an additional offset -0.6 mm.
    # TODO: this is also still a warm length.
    z0_string = b.top_plate_z_pos - 410.1 - 12  # from CAD model.

    # deliberately use max and range here. The code does not support sparse strings (i.e. with
    # unpopulated slots, that are _not_ at the end. In those cases it should produce a KeyError.
    max_unit_id = max(string_slots.keys())
    # the cables of all detectors below a unit run up past it as one bundle (as in legend-pygeom-l1000).
    string_info["n_units"] = max_unit_id
    string_info["cable_z_end"] = cable_z_end
    string_info["cable_r_max"] = (
        (string_meta.minishroud_radius_in_mm or math.inf) - MINISHROUD_THICKNESS - 0.001
    )
    # minishroud lid, crossed by the top bundles: bottom z, top z of its bottom plate, inner radius of its wall.
    string_info["cable_lid"] = None
    if string_meta.minishroud_radius_in_mm is not None:
        lid_z = z0_string + 15
        lid_r = string_meta.minishroud_radius_in_mm - MINISHROUD_END_THICKNESS
        string_info.cable_lid = (lid_z, lid_z + MINISHROUD_END_THICKNESS, lid_r - MINISHROUD_THICKNESS)

    total_rod_length = 0
    for hpge_unit_id_in_string in range(1, max_unit_id + 1):
        det_unit = string_slots[hpge_unit_id_in_string]

        total_rod_length += det_unit.rodlength_cold
        z_unit_bottom = z0_string - total_rod_length

        # the copper pins of the unit above limit the space above this unit; for the topmost unit, the same
        # distance below the upper end of the unit region is kept free.
        z_unit_above_bottom = z_unit_bottom + det_unit.rodlength_cold
        unit_above = string_slots.get(hpge_unit_id_in_string - 1, det_unit)
        z_ceiling = min(z_unit_above_bottom, _hpge_unit_pin_bottom(z_unit_above_bottom, unit_above))

        _place_hpge_unit(z_unit_bottom, det_unit, string_info, b, z_ceiling)

    # the copper rod is slightly longer after the last detector (estimate from CAD model, probably does
    # not match reality).
    copper_rod_length_from_z0 = total_rod_length + 3.5
    copper_rod_length = copper_rod_length_from_z0 + 12
    copper_rod_r = string_meta.rod_radius_in_mm

    if string_meta.minishroud_radius_in_mm is not None:
        minishroud_length = MINISHROUD_LENGTH[0] + string_meta.get("minishroud_delta_length_in_mm", 0)
        assert total_rod_length < minishroud_length
        assert copper_rod_r < string_meta.minishroud_radius_in_mm - 0.75
        nms = _get_nylon_mini_shroud(
            string_meta.minishroud_radius_in_mm,
            minishroud_length,
            b.materials,
            b.registry,
            minishroud_name="minishroud_tube",
        )
        z_nms = z0_string - copper_rod_length_from_z0 + minishroud_length / 2 - MINISHROUD_END_THICKNESS - 0.1
        nms_pv = geant4.PhysicalVolume(
            [0, 0, 0],
            [x_pos, y_pos, z_nms],
            nms,
            f"minishroud_tube_string{string_id}",
            b.mother_lv,
            b.registry,
        )
        _add_nms_surfaces(nms_pv, b.mother_pv, b.materials, b.registry)
        nms_top = _get_nylon_mini_shroud(
            lid_r,
            MINISHROUD_LENGTH[1],
            b.materials,
            b.registry,
            min_radius=10,
            minishroud_name="minishroud_lid",
        )
        nms_pv = geant4.PhysicalVolume(
            [0, 0, 0],
            [x_pos, y_pos, lid_z + MINISHROUD_LENGTH[1] / 2],
            nms_top,
            f"minishroud_lid_string{string_id}",
            b.mother_lv,
            b.registry,
        )
        _add_nms_surfaces(nms_pv, b.mother_pv, b.materials, b.registry)

    support, tristar = _get_support_structure(string_slots[1].baseplate, b)
    if support is not None:
        geant4.PhysicalVolume(
            [0, 0, np.deg2rad(30) + string_rot],
            [x_pos, y_pos, z0_string + 12],  # this offset of 12 is measured from the CAD file.
            support,
            f"hpge_string_support_hanger_copper_string{string_id}",
            b.mother_lv,
            b.registry,
        )
    if tristar is not None:
        geant4.PhysicalVolume(
            [0, 0, string_rot],
            [x_pos, y_pos, z0_string + 12 - 1e-6],  # this offset of 12 is measured from the CAD file.
            tristar,
            f"hpge_string_support_tristar_copper_string{string_id}",
            b.mother_lv,
            b.registry,
        )

    copper_rod_name = f"hpge_string_support_rod_copper_string{string_id}"
    # the rod has a radius of 1.5 mm, but this would overlap with the coarse model of the PPC top PEN ring.
    copper_rod = geant4.solid.Tubs(
        copper_rod_name, 0, COPPER_ROD_RADIUS, copper_rod_length, 0, 2 * math.pi, b.registry
    )
    copper_rod = geant4.LogicalVolume(copper_rod, b.materials.metal_copper, copper_rod_name, b.registry)
    copper_rod.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    for i in range(3):
        copper_rod_th = np.deg2rad(-30 - i * 120)
        delta = copper_rod_r * string_rot_m @ np.array([np.cos(copper_rod_th), np.sin(copper_rod_th)])
        geant4.PhysicalVolume(
            [0, 0, 0],
            [x_pos + delta[0], y_pos + delta[1], z0_string + 12 - copper_rod_length / 2],
            copper_rod,
            f"hpge_string_support_rod_copper_string{string_id}_{i}",
            b.mother_lv,
            b.registry,
        )


def _place_empty_string(string_id: int, b: core.InstrumentationData):
    """Place an empty string (i.e. with no HPGe detectors), optionally with a counterweight."""
    string_meta = b.special_metadata.hpge_string[string_id]

    angle_in_rad = math.pi * string_meta.angle_in_deg / 180
    x_pos = string_meta.radius_in_mm * math.cos(angle_in_rad)
    y_pos = -string_meta.radius_in_mm * math.sin(angle_in_rad)
    # rotation angle for anything in the string.
    string_rot = -np.pi + angle_in_rad

    # offset the height of the string by the length of the string support rod.
    # TODO: this is also still a warm length.
    z0_string = b.top_plate_z_pos - 410.1  # from CAD model.

    if "hpge_string_support_hanger_copper_short" not in b.registry.logicalVolumeDict:
        support_lv = _read_model(
            "StringSupportStructure-short.stl",
            "hpge_string_support_hanger_copper_short",
            b.materials.metal_copper,
            b,
        )
        if support_lv is not None:
            support_lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    else:
        support_lv = b.registry.logicalVolumeDict["hpge_string_support_hanger_copper_short"]

    if support_lv is not None:
        geant4.PhysicalVolume(
            [0, 0, np.deg2rad(30) + string_rot],
            [x_pos, y_pos, z0_string],
            support_lv,
            f"hpge_string_support_hanger_copper_string{string_id}",
            b.mother_lv,
            b.registry,
        )

    # add the optional steel counterweight to the empty string.
    string_content = string_meta.get("empty_string_content") or []
    if len(string_content) == 0:
        return
    if len(string_content) != 1 or string_content[0] not in ("counterweight", "counterweight_ttx"):
        msg = f"invalid empty string content {string_content}"
        raise ValueError(msg)
    has_counterweight = string_content[0] in ("counterweight", "counterweight_ttx")
    wrap_tetratex = has_counterweight and string_content[0] == "counterweight_ttx"

    if has_counterweight:
        counterweight_height = 513  # mm
        counterweight_name = "counterweight" + ("_wrapped" if wrap_tetratex else "")
        if counterweight_name not in b.registry.logicalVolumeDict:
            counterweight = geant4.solid.Tubs(
                counterweight_name, 0, 77 / 2, counterweight_height, 0, 2 * math.pi, b.registry, "mm"
            )
            counterweight = geant4.LogicalVolume(
                counterweight, b.materials.metal_steel, counterweight_name, b.registry
            )
            counterweight.pygeom_color_rgba = [1, 1, 1, 1] if wrap_tetratex else [0.5, 0.5, 0.5, 1]

        # account for the shorter hanger (compared to an active string), and the distance between copper
        # hanger and weight (the latter is estimated from photos).
        counterweight_z = z0_string + 130.5 - 30 - counterweight_height / 2
        counterweight_pv = geant4.PhysicalVolume(
            [0, 0, 0],
            [x_pos, y_pos, counterweight_z],
            b.registry.logicalVolumeDict[counterweight_name],
            f"hpge_string_support_counterweight_steel_string{string_id}",
            b.mother_lv,
            b.registry,
        )

        if wrap_tetratex:
            # note: no volume that actually has tetratex material, here. The surface alone should be fine
            # (propagation of light into the volume will not occur with this surface).
            geant4.BorderSurface(
                f"bsurface_lar_ttx_{string_id}",
                b.mother_pv,
                counterweight_pv,
                b.materials.surfaces.to_tetratex,
                b.registry,
            )


# Those dimensions are from an email from A. Lubashevskiy to L. Varriano on Dec 12, 2023; on the NMS made at
# TUM in May 2022.
MINISHROUD_THICKNESS = 0.125  # mm
MINISHROUD_END_THICKNESS = 2 * MINISHROUD_THICKNESS
MINISHROUD_LENGTH = (1000, 20)

# Ultem insulators (see _get_insulator): a flap below the detector edge and a lip beside the detector, with the
# hole for the copper rod at INSULATOR_HOLE_OFFSET from the outer end.
INSULATOR_LENGTH = 16.5  # mm, radially
INSULATOR_WIDTH = 7  # mm
INSULATOR_HEIGHT = 5.5  # mm, flap and lip
INSULATOR_HOLE_OFFSET = 1.5  # mm
COPPER_ROD_RADIUS = 1.40  # mm, the real rod has 1.5 mm (see _place_hpge_string)

# PEN microshrouds around single detectors (runtime config "hpge_microshrouds"), with the default values of the
# config options. CLEARANCE is the distance to the other parts of the detector unit.
MICROSHROUD_DEFAULTS = {"gap_in_mm": 2.0, "top_gap_in_mm": 2.0, "thickness_in_mm": 0.075, "uid": 10030}
MICROSHROUD_CLEARANCE = 0.05  # mm


def _get_pen_plate(
    size: str,
    b: core.InstrumentationData,
) -> geant4.LogicalVolume:
    if size not in ["small", "medium", "medium_ortec", "large", "xlarge", "ppc_small"]:
        msg = f"Invalid PEN-plate size {size}"
        raise ValueError(msg)

    pen_lv_name = f"pen_{size}"
    if pen_lv_name not in b.registry.logicalVolumeDict:
        pen_file = f"BasePlate_{size}.stl" if size != "ppc_small" else "TopPlate_ppc.stl"
        pen_lv = _read_model(pen_file, pen_lv_name, b.materials.pen, b)
        if pen_lv is not None:
            pen_lv.pygeom_color_rgba = (1, 1, 1, 0.3)

    return b.registry.logicalVolumeDict.get(pen_lv_name)


def _get_support_structure(
    size: str,
    b: core.InstrumentationData,
) -> tuple[geant4.LogicalVolume, geant4.LogicalVolume]:
    """Get the (simplified) support structure and the tristar of the requested size.

    .. note :: Both models' coordinate origins are a the top face of the tristar structure."""
    if "hpge_string_support_hanger_copper" not in b.registry.logicalVolumeDict:
        support_lv = _read_model(
            "StringSupportStructure.stl",
            "hpge_string_support_hanger_copper",
            b.materials.metal_copper,
            b,
        )
        if support_lv is not None:
            support_lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    else:
        support_lv = b.registry.logicalVolumeDict["hpge_string_support_hanger_copper"]

    tristar_lv_name = f"hpge_string_support_tristar_copper_{size}"
    if tristar_lv_name not in b.registry.logicalVolumeDict:
        tristar_lv = _read_model(f"TriStar_{size}.stl", tristar_lv_name, b.materials.metal_copper, b)
        if tristar_lv is not None:
            tristar_lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    else:
        tristar_lv = b.registry.logicalVolumeDict[tristar_lv_name]

    return support_lv, tristar_lv


def _get_nylon_mini_shroud(
    radius: int,
    length: int,
    materials: materials.OpticalMaterialRegistry,
    registry: geant4.Registry,
    min_radius: int = 0,
    minishroud_name: str = "minishroud",
) -> geant4.LogicalVolume:
    """Create a nylon/TPB funnel of the given outer dimensions, which will be closed at the bottom.

    .. note:: this can also be used for calibration tubes.
    """
    shroud_name = f"{minishroud_name}_{radius:.2f}x{length:.2f}"
    if shroud_name not in registry.logicalVolumeDict:
        outer = geant4.solid.Tubs(f"{shroud_name}_outer", min_radius, radius, length, 0, 2 * np.pi, registry)
        inner = geant4.solid.Tubs(
            f"{shroud_name}_inner",
            0,
            radius - MINISHROUD_THICKNESS,
            length,
            0,
            2 * np.pi,
            registry,
        )
        # subtract the slightly smaller solid from the larger one, to get a hollow and closed volume.
        inner_z = MINISHROUD_END_THICKNESS
        shroud = geant4.solid.Subtraction(shroud_name, outer, inner, [[0, 0, 0], [0, 0, inner_z]], registry)
        nms_lv = geant4.LogicalVolume(shroud, materials.tpb_on_nylon, shroud_name, registry)
        nms_lv.pygeom_color_rgba = (0.55, 0.79, 0.97, 0.1)

    return registry.logicalVolumeDict[shroud_name]


def _add_pen_surfaces(
    pen_pv: geant4.PhysicalVolume,
    mother_pv: geant4.LogicalVolume,
    mats: materials.OpticalMaterialRegistry,
    reg: geant4.Registry,
):
    # between LAr and PEN we need a surface in both directions.
    geant4.BorderSurface("bsurface_lar_pen_" + pen_pv.name, mother_pv, pen_pv, mats.surfaces.lar_to_pen, reg)
    geant4.BorderSurface("bsurface_tpb_pen_" + pen_pv.name, pen_pv, mother_pv, mats.surfaces.lar_to_pen, reg)


def _add_nms_surfaces(
    nms_pv: geant4.PhysicalVolume,
    mother_pv: geant4.LogicalVolume,
    mats: materials.OpticalMaterialRegistry,
    reg: geant4.Registry,
):
    # between LAr and the NMS we need a surface in both directions.
    geant4.BorderSurface("bsurface_lar_nms_" + nms_pv.name, mother_pv, nms_pv, mats.surfaces.lar_to_tpb, reg)
    geant4.BorderSurface("bsurface_nms_lar_" + nms_pv.name, nms_pv, mother_pv, mats.surfaces.lar_to_tpb, reg)


def _resolve_microshrouds(cfg: AttrsDict | None, det_names: list[str]) -> dict[str, AttrsDict]:
    """Get the microshroud settings of each detector that gets one, from the ``hpge_microshrouds`` config."""
    if cfg is None:
        return {}
    invalid = set(cfg.keys()) - {"detectors", *MICROSHROUD_DEFAULTS}
    if invalid:
        msg = f"invalid hpge_microshrouds options {sorted(invalid)}"
        raise ValueError(msg)
    detectors = cfg.get("detectors")
    if detectors is None or (isinstance(detectors, str) and detectors != "all"):
        msg = f'hpge_microshrouds.detectors must be "all" or a list of detector names, not {detectors!r}'
        raise ValueError(msg)
    settings = AttrsDict({k: cfg.get(k, v) for k, v in MICROSHROUD_DEFAULTS.items()})
    for key in ("gap_in_mm", "top_gap_in_mm"):
        if settings[key] <= MICROSHROUD_CLEARANCE:
            msg = (
                f"hpge_microshrouds.{key} must be larger than the {MICROSHROUD_CLEARANCE} mm clearance "
                f"to the other parts, not {settings[key]}"
            )
            raise ValueError(msg)

    if detectors == "all":
        selected = [name for name in det_names if not name.startswith("P")]
        ppcs = sorted(set(det_names) - set(selected))
        if ppcs:
            log.warning("no microshrouds around PPC detectors (not implemented): %s", ", ".join(ppcs))
    else:
        selected = list(detectors)
        unknown = sorted(set(selected) - set(det_names))
        if unknown:
            msg = f"hpge_microshrouds: detectors {unknown} are not in the channel map"
            raise ValueError(msg)
        ppcs = [name for name in selected if name.startswith("P")]
        if ppcs:
            msg = f"hpge_microshrouds: microshrouds around PPC detectors {ppcs} are not implemented"
            raise NotImplementedError(msg)

    return dict.fromkeys(selected, settings)


def _place_microshroud(
    det_unit: HPGeDetUnit,
    string_info: AttrsDict,
    z_pos: dict,
    thickness: dict,
    z_ceiling: float,
    b: core.InstrumentationData,
) -> None:
    """Place a PEN microshroud around a single detector.

    No other part of the detector unit is moved. The microshroud consists of

    - a bottom film lying on the PEN base plate (in the gap below the detector that the insulator flaps
      leave), with cut-outs for the insulator flaps,
    - a cylinder around the detector, notched where the insulators cross it,
    - a top face above the detector, notched where it crosses the flaps of top insulators.

    The cylinder radius is reduced if the requested gap does not fit inside the copper rods and the
    vertical flat cables, and the top gap if it does not fit below the unit above (both with a warning).
    All parts are (segments of) Tubs, separated by the safety distance.
    """
    ms = det_unit.microshroud
    assert ms is not None
    t_film = ms.thickness_in_mm
    safety = thickness["safety"]
    clearance = MICROSHROUD_CLEARANCE
    rod_r = string_info.meta.rod_radius_in_mm
    origins = FE_INS_ORIGINS[det_unit.baseplate]

    # cylinder: inside the copper rods and the vertical parts of the cables of this and all lower units.
    limits = {
        "copper rods": rod_r - COPPER_ROD_RADIUS,
        "signal cable": _signal_cable_distance(origins["signal"]) + SIGNAL_CABLE_LINE_X,
        "HV cable": _hv_cable_distance(origins["hv"]) + HV_CABLE_LINE_X,
    }
    limit = min(limits, key=limits.__getitem__)
    gap = min(ms.gap_in_mm, limits[limit] - clearance - t_film - det_unit.radius)
    if gap <= clearance:
        msg = (
            f"no space for a microshroud around {det_unit.name}: {limits[limit] - det_unit.radius:.2f} mm between "
            f"the detector side and the {limit}, for a {t_film:.3f} mm film"
        )
        raise ValueError(msg)
    if gap < ms.gap_in_mm:
        log.warning("microshroud gap of %s reduced to %.3f mm (limited by the %s)", det_unit.name, gap, limit)
    r_in = det_unit.radius + gap
    r_out = r_in + t_film

    # top face: below the lowest part above this unit.
    z_det_top = z_pos["det"] + det_unit.height
    top_gap = min(ms.top_gap_in_mm, z_ceiling - clearance - t_film - z_det_top)
    if top_gap <= clearance:
        msg = (
            f"no space for a microshroud top face above {det_unit.name}: {z_ceiling - z_det_top:.2f} mm between "
            f"the detector top and the parts above, for a {t_film:.3f} mm film"
        )
        raise ValueError(msg)
    if top_gap < ms.top_gap_in_mm:
        log.warning("microshroud top gap of %s reduced to %.3f mm", det_unit.name, top_gap)
    z_top_face = z_det_top + top_gap

    # the insulators (see _place_front_end_and_insulators), at the angles of the copper rods.
    flap = thickness["insulator"]
    lip = INSULATOR_HEIGHT - flap
    z_lip_top = z_pos["insulator"] + flap / 2 + lip
    z_top_lip_bottom = z_pos["insulator_top"] - flap / 2 - lip
    z_top_flap_top = z_pos["insulator_top"] + flap / 2
    r_flap = rod_r - INSULATOR_LENGTH + INSULATOR_HOLE_OFFSET - clearance  # inner end of the flaps
    half_width = INSULATOR_WIDTH / 2 + clearance
    notch_angles = []
    for i in range(3):
        th = np.deg2rad(-30 - i * 120)
        v = string_info.rot_m @ np.array([np.cos(th), np.sin(th)])
        notch_angles.append(math.atan2(v[1], v[0]))

    def face(name: str, z_low: float) -> list:
        """A face of the microshroud: notched outside r_flap, if the flaps reach inside the cylinder."""
        if r_flap >= r_out:
            return [(name, 0, r_out, z_low, z_low + t_film, None)]
        return [
            (f"{name}_center", 0, r_flap - safety, z_low, z_low + t_film, None),
            (name, r_flap, r_out, z_low, z_low + t_film, math.asin(half_width / r_flap)),
        ]

    wall_notch = math.asin(half_width / r_in)
    z_bottom = z_pos["pen"] + thickness["pen"] / 2 + safety  # on the PEN base plate
    z_wall = z_bottom + t_film + safety
    z_notch_low = z_lip_top + clearance
    pieces = face("bottom", z_bottom)
    pieces.append(("wall_low", r_in, r_out, z_wall, z_notch_low, wall_notch))
    if det_unit.has_top_insulators:
        z_notch_high = z_top_lip_bottom - clearance
        assert z_notch_low + safety < z_notch_high
        pieces.append(("wall", r_in, r_out, z_notch_low + safety, z_notch_high - safety, None))
        pieces.append(("wall_high", r_in, r_out, z_notch_high, z_top_face - safety, wall_notch))
    else:
        assert z_notch_low + safety < z_top_face - safety
        pieces.append(("wall", r_in, r_out, z_notch_low + safety, z_top_face - safety, None))
    if det_unit.has_top_insulators and z_top_face < z_top_flap_top + clearance:
        pieces += face("top", z_top_face)
    else:
        pieces.append(("top", 0, r_out, z_top_face, z_top_face + t_film, None))

    for piece, r_min, r_max, z_low, z_high, notch in pieces:
        if notch is None:
            segments = [(0, 2 * math.pi)]
        else:
            a = sorted(notch_angles)
            segments = [(a[k] + notch, (a[(k + 1) % 3] - a[k]) % (2 * math.pi) - 2 * notch) for k in range(3)]
        for k, (phi_start, phi_delta) in enumerate(segments):
            name = f"hpge_assembly_microshroud_pen_{det_unit.name}_{piece}"
            name += f"_{k}" if len(segments) > 1 else ""
            solid = geant4.solid.Tubs(name, r_min, r_max, z_high - z_low, phi_start, phi_delta, b.registry)
            lv = geant4.LogicalVolume(solid, b.materials.pen, name, b.registry)
            lv.pygeom_color_rgba = (1, 1, 1, 0.3)
            pv = geant4.PhysicalVolume(
                [0, 0, 0],
                [string_info.x, string_info.y, (z_low + z_high) / 2],
                lv,
                name,
                b.mother_lv,
                b.registry,
            )
            _add_pen_surfaces(pv, b.mother_pv, b.materials, b.registry)
            pv.set_pygeom_active_detector(
                RemageDetectorInfo(
                    "scintillator", ms.uid, {}, allow_uid_reuse=True, ntuple_name="pen_microshroud"
                )
            )

    log.debug(
        "microshroud of %s: gap %.3f mm, top gap %.3f mm, %d volumes",
        det_unit.name,
        gap,
        top_gap,
        len(pieces),
    )


def _signal_cable_distance(signal_origin: float) -> float:
    """Distance of the signal cable from the string axis, at the clamp."""
    return signal_origin + 7.5 / 2 + 0.1


def _hv_cable_distance(hv_origin: float) -> float:
    """Distance of the HV cable from the string axis, at the clamp."""
    return hv_origin - 3 + 2 * 2e-9


# flat cables: radius of the bend from the clamp up along the string, and the distance (mm) of the bend start
# from the clamp's cable origin. The vertical parts of the cables run at the `*_LINE_X` distance.
CABLE_BEND_R = 3.08
HV_CABLE_BEND_X = 9.5
HV_CABLE_LINE_X = HV_CABLE_BEND_X + CABLE_BEND_R
SIGNAL_CABLE_BEND_X = 16 + 23.25 / 3
SIGNAL_CABLE_LINE_X = SIGNAL_CABLE_BEND_X + CABLE_BEND_R
# gap between the separately placed parts of a cable, to avoid overlaps and touching surfaces.
CABLE_PARTS_GAP = 0.001


def _cable_bundle_size(n_cables: int, cable_thickness: float, d_line: float, r_max: float) -> tuple:
    """Thickness and width (mm) of a bundle of `n_cables` flat cables, 2 mm wide.

    The bundle starts at the distance `d_line` (mm) from the string axis and grows away from it. If it would
    reach beyond the distance `r_max`, it is made thinner and wider, with the same cross section.
    """
    thick = n_cables * cable_thickness
    while math.hypot(d_line + thick, max(1.0, n_cables * cable_thickness / thick)) > r_max - 0.001:
        thick -= 0.001
        assert thick >= cable_thickness, (
            f"cables at {d_line:.2f} mm from the string axis exceed {r_max:.2f} mm"
        )
    return thick, 2.0 * n_cables * cable_thickness / thick


def _place_cable_above_lid(
    kind: str,
    direction: np.ndarray,
    d_line: float,
    bundle: tuple,
    z_start: float,
    z_end: float,
    string_info: AttrsDict,
    b: core.InstrumentationData,
) -> None:
    """Top cable bundle of a string above the minishroud lid, from `z_start` to `z_end` (mm).

    The bundle (thickness, width) starts at the distance `d_line` (mm) from the string axis, in the
    horizontal `direction` (unit vector).
    """
    thick, width = bundle
    name = f"cable_{kind}_above_lid_string{string_info.id}"
    lv = geant4.LogicalVolume(
        geant4.solid.Box(name, thick, width, z_end - z_start, b.registry),
        b.materials.metal_copper,
        name,
        b.registry,
    )
    lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    x, y = np.array([string_info.x, string_info.y]) + (d_line + thick / 2) * direction
    geant4.PhysicalVolume(
        [0, 0, math.atan2(-direction[1], direction[0])],
        [x, y, (z_start + z_end) / 2],
        lv,
        f"hpge_{name}",
        b.mother_lv,
        b.registry,
    )


def _get_hv_cable(
    name: str,
    cable_thickness: float,
    bundle: tuple,
    z_end: float,
    b: core.InstrumentationData,
    ppc: tuple | None = None,
):
    """Flat HV cable: a bend at the clamp edge (x = 9.5 mm), then a vertical part up to `z_end`. The vertical
    part is a bundle of cables with ``bundle = (thickness, width)``.

    All lengths are in mm. x points away from the string axis, z up from the clamp center.

    For the top contact of PPCs, ``ppc = (axis_x, angle, z_start, bundle_below)``: after the bend, the cable
    runs along a 2 mm high arc around the string axis at (`axis_x`, 0) to the line of the other HV cables,
    in the direction `angle` (in rad, from the x axis). The vertical part runs on that line from `z_start`.
    Up to the top of the arc, it is `bundle_below`, without the cable of this detector (None if no cable is
    below); the arc ends at the side of that bundle.
    """
    t = cable_thickness
    r = CABLE_BEND_R
    g = CABLE_PARTS_GAP
    parts = [
        (
            _cable_part_lv(
                "cable_hv_curve",
                lambda n: geant4.solid.Tubs(n, r, r + t, 2.0, 0, math.pi / 2.0, b.registry),
                b,
            ),
            [[-np.pi / 2, 0, 0], [HV_CABLE_BEND_X, 0, r + t / 2]],
        ),
    ]
    # the upper end of the curve is at z = r + t/2.
    line_xy, angle = np.array([HV_CABLE_LINE_X, 0]), 0.0
    segments = [(r + t / 2 + g, z_end, bundle)]
    if ppc is not None:
        axis_x, angle, z_start, below = ppc
        d_line = HV_CABLE_LINE_X - axis_x
        line_xy = np.array([axis_x, 0]) + d_line * np.array([math.cos(angle), math.sin(angle)])
        # end the arc at the side of the bundle below, if there is one.
        arc_angle = angle
        if below is not None:
            arc_angle -= math.copysign(math.asin((below[1] / 2 + g) / d_line), angle)
        z_arc = r + t / 2 + g
        parts.append(
            (
                _cable_part_lv(
                    f"{name}_arc",
                    lambda n: geant4.solid.Tubs(
                        n, d_line, d_line + t, 2.0, min(0, arc_angle), abs(arc_angle), b.registry
                    ),
                    b,
                ),
                [[0, 0, 0], [axis_x, 0, z_arc + 1]],
            )
        )
        segments = [(z_arc + 2 + g, z_end, bundle)]
        if below is not None:
            segments.insert(0, (z_start, z_arc + 2, below))

    for i, (z0, z1, (thick, width)) in enumerate(segments):
        xy = line_xy + thick / 2 * np.array([math.cos(angle), math.sin(angle)])
        parts.append(
            (
                _cable_part_lv(
                    f"{name}_along_string_{i}",
                    lambda n, dims=(thick, width, z1 - z0): geant4.solid.Box(n, *dims, b.registry),
                    b,
                ),
                [[0, 0, angle], [*xy, (z0 + z1) / 2]],
            )
        )

    return [part[0] for part in parts], [part[1] for part in parts]


def _get_hv_clamp(clamp_thickness: float, b: core.InstrumentationData):
    holes = [[-3.45, 4, 0], [-3.45, -4, 0]]
    if "ultem_clamp_hv" in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict["ultem_clamp_hv"], holes

    hv_clamp_bulk = geant4.solid.Box("ultem_clamp_hv_bulk", 13, 13, clamp_thickness, b.registry, "mm")

    clamp_hole = geant4.solid.Tubs(
        "ultem_clamp_hv_hole", 0, 1.5, clamp_thickness, 0, 2 * math.pi, b.registry, "mm"
    )
    clamp_springhole = geant4.solid.Box("ultem_clamp_signal_hole", 13.1, 0.901, 0.251, b.registry, "mm")
    clamp_holes = geant4.solid.MultiUnion(
        "ultem_clamp_hv_holes",
        [clamp_hole, clamp_hole, clamp_springhole],
        [[[0, 0, 0], holes[0]], [[0, 0, 0], holes[1]], [[0, 0, 0], [0, 0, 0]]],
        b.registry,
    )
    hv_clamp = geant4.solid.Subtraction(
        "ultem_clamp_hv", hv_clamp_bulk, clamp_holes, [[0, 0, 0], [0, 0, 0]], b.registry
    )
    hv_clamp = geant4.LogicalVolume(hv_clamp, b.materials.ultem, "ultem_clamp_hv", b.registry)
    return hv_clamp, holes


def _get_signal_cable(
    name: str,
    cable_thickness: float,
    bundle: tuple,
    z_end: float,
    b: core.InstrumentationData,
):
    """Flat signal cable: from the LMFE end (x = 16 mm) out to a bend, then a vertical part up to `z_end`.
    The vertical part is a bundle of cables with ``bundle = (thickness, width)``.

    All lengths are in mm. x points away from the string axis. Heights are given above the clamp center;
    the solid is placed upside down, so up is -z here.
    """
    t = cable_thickness
    r = CABLE_BEND_R
    g = CABLE_PARTS_GAP
    thick, width = bundle
    parts = [
        (
            _cable_part_lv(
                "cable_signal_clamp_to_curve",
                lambda n: geant4.solid.Box(n, SIGNAL_CABLE_BEND_X - g - 16, 2, t, b.registry),
                b,
            ),
            [[0, 0, 0], [(16 + SIGNAL_CABLE_BEND_X - g) / 2, 0, 0]],
        ),
        (
            _cable_part_lv(
                "cable_signal_curve",
                lambda n: geant4.solid.Tubs(n, r, r + t, 2.0, 0, math.pi / 2.0, b.registry),
                b,
            ),
            [[+np.pi / 2, 0, 0], [SIGNAL_CABLE_BEND_X, 0, -r - t / 2]],
        ),
        (
            # the lower end of the curve is at z = -(r + t/2).
            _cable_part_lv(
                f"{name}_along_string",
                lambda n: geant4.solid.Box(n, thick, width, z_end - r - t / 2 - g, b.registry),
                b,
            ),
            [[0, 0, 0], [SIGNAL_CABLE_LINE_X + thick / 2, 0, -(r + t / 2 + g + z_end) / 2]],
        ),
    ]
    return [part[0] for part in parts], [part[1] for part in parts]


def _cable_part_lv(name: str, make_solid, b: core.InstrumentationData) -> geant4.LogicalVolume:
    """Get the (cached) copper logical volume named ``name`` for a part of a cable.

    The solid is only created with ``make_solid(name)`` if no logical volume with this name exists yet, so
    parts that are identical for all detectors share a single logical volume.
    """
    if name in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict[name]

    lv = geant4.LogicalVolume(make_solid(name), b.materials.metal_copper, name, b.registry)
    lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    return lv


def _get_signal_clamp_and_lmfe(
    clamp_thickness: float,
    b: core.InstrumentationData,
):
    holes = [[0.25, 5.05, 0], [0.25, -5.05, 0]]
    if "lmfe" in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict["ultem_clamp_signal"], b.registry.logicalVolumeDict["lmfe"], holes

    signal_clamp_mid = geant4.solid.Box(
        "ultem_clamp_signal_mid",
        7.5,
        9.5,
        clamp_thickness,
        b.registry,
        "mm",
    )
    signal_clamp_side = geant4.solid.Box(
        "ultem_clamp_signal_side",
        27,
        3,
        clamp_thickness,
        b.registry,
        "mm",
    )
    signal_clamp_bulk = geant4.solid.MultiUnion(
        "ultem_clamp_signal_bulk",
        [signal_clamp_mid, signal_clamp_side, signal_clamp_side],
        [
            [[0, 0, 0], [0, 0, 0]],
            [
                [0, 0, 0],
                [
                    (signal_clamp_side.pX - signal_clamp_mid.pX) / 2,
                    +(signal_clamp_mid.pY + signal_clamp_side.pY) / 2,
                    0,
                ],
            ],
            [
                [0, 0, 0],
                [
                    (signal_clamp_side.pX - signal_clamp_mid.pX) / 2,
                    -(signal_clamp_mid.pY + signal_clamp_side.pY) / 2,
                    0,
                ],
            ],
        ],
        b.registry,
    )

    clamp_hole = geant4.solid.Tubs(
        "signal_clamp_hole", 0, 1.5, clamp_thickness, 0, 2 * math.pi, b.registry, "mm"
    )
    clamp_springhole = geant4.solid.Box("signal_clamp_springhole", 10, 0.901, 0.251, b.registry, "mm")
    clamp_holes = geant4.solid.MultiUnion(
        "signal_clamp_holes",
        [clamp_hole, clamp_hole, clamp_springhole],
        [[[0, 0, 0], holes[0]], [[0, 0, 0], holes[1]], [[0, 0, 0], [0, 0, 0]]],
        b.registry,
    )
    signal_clamp = geant4.solid.Subtraction(
        "ultem_clamp_signal", signal_clamp_bulk, clamp_holes, [[0, 0, 0], [0, 0, 0]], b.registry
    )

    signal_lmfe = geant4.solid.Box("lmfe", 16, 8, 0.5, b.registry, "mm")

    signal_clamp_lv = geant4.LogicalVolume(signal_clamp, b.materials.ultem, "ultem_clamp_signal", b.registry)

    signal_lmfe_lv = geant4.LogicalVolume(
        signal_lmfe, b.materials.silica, "lmfe", b.registry
    )  # suprasil is quartz glass.

    return signal_clamp_lv, signal_lmfe_lv, holes


def _get_weldment(
    weldment_flap_thickness: float,
    b: core.InstrumentationData,
):
    if "hpge_support_copper_weldment" in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict["hpge_support_copper_weldment"]

    safety_margin = 0.1
    weldment_flap = geant4.solid.Box(
        "hpge_support_copper_weldment_flap",
        19,
        5,
        weldment_flap_thickness,
        b.registry,
        "mm",
    )

    weldment_clamp = geant4.solid.Box(
        "hpge_support_copper_weldment_clamp",
        6.7,
        5,
        1.5,  # 3 mm total height around the rod
        b.registry,
        "mm",
    )

    # Union the flap and clamp
    weldment_without_hole = geant4.solid.Union(
        "hpge_support_copper_weldment_without_hole",
        weldment_flap,
        weldment_clamp,
        [[0, 0, 0], [19 / 2.0 - 6.7 / 2.0, 0, -1.5 / 2.0 - weldment_flap_thickness / 2.0]],
        b.registry,
    )

    weldment_carving_hole = geant4.solid.Tubs(
        "hpge_support_copper_weldment_carving_hole",
        0,
        1.5 + safety_margin,
        2 * (weldment_flap_thickness + 2.2),
        0,
        math.pi * 2,
        b.registry,
        "mm",
    )

    # Perform subtraction only once
    weldment_top = geant4.solid.Subtraction(
        "hpge_support_copper_weldment",
        weldment_without_hole,
        weldment_carving_hole,
        [[0, 0, 0], [7, 0, 0]],  # Adjust the position of the hole as needed
        b.registry,
    )

    weldment_top_lv = geant4.LogicalVolume(
        weldment_top,
        b.materials.metal_copper,
        "hpge_support_copper_weldment",
        b.registry,
    )
    weldment_top_lv.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)

    return weldment_top_lv


def _get_insulator(
    insulator_du_holder_flap_thickness: float,
    insulator_top_length: float,
    b: core.InstrumentationData,
):
    name_prefix = f"hpge_assembly_insulator_ultem_{insulator_top_length:.2f}"
    if name_prefix in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict[name_prefix]

    insulator_du_holder_flap = geant4.solid.Box(
        f"{name_prefix}_flap",
        INSULATOR_LENGTH,
        INSULATOR_WIDTH,
        insulator_du_holder_flap_thickness,
        b.registry,
        "mm",
    )

    safety_margin = 0.1
    safety_margin_touching_detector = 0.25
    top_length = insulator_top_length - safety_margin_touching_detector

    insulator_du_holder_clamp = geant4.solid.Box(
        f"{name_prefix}_clamp",
        top_length,
        INSULATOR_WIDTH,
        INSULATOR_HEIGHT - insulator_du_holder_flap_thickness,
        b.registry,
        "mm",
    )

    # Union the flap and clamp
    insulator_du_holder_without_hole = geant4.solid.Union(
        f"{name_prefix}_without_hole",
        insulator_du_holder_flap,
        insulator_du_holder_clamp,
        [
            [0, 0, 0],
            [
                INSULATOR_LENGTH / 2.0 - top_length / 2.0,
                0,
                (INSULATOR_HEIGHT - insulator_du_holder_flap_thickness) / 2.0
                + insulator_du_holder_flap_thickness / 2.0,
            ],
        ],
        b.registry,
    )

    insulator_du_holder_carving_hole = geant4.solid.Tubs(
        f"{name_prefix}_carving_hole",
        0,
        1.5 + safety_margin,
        3 * INSULATOR_HEIGHT,
        0,
        math.pi * 2,
        b.registry,
        "mm",
    )

    # Perform subtraction only once
    insulator_du_holder = geant4.solid.Subtraction(
        name_prefix,
        insulator_du_holder_without_hole,
        insulator_du_holder_carving_hole,
        [[0, 0, 0], [INSULATOR_LENGTH / 2.0 - INSULATOR_HOLE_OFFSET, 0, 0]],
        b.registry,
    )

    insulator_du_holder_lv = geant4.LogicalVolume(
        insulator_du_holder,
        b.materials.ultem,
        name_prefix,
        b.registry,
    )
    insulator_du_holder_lv.pygeom_color_rgba = (0.64, 0.54, 0.31, 1)

    return insulator_du_holder_lv


def _get_cu_pin(length: float, b: core.InstrumentationData):
    pin_name = f"hpge_du_pin_{length:.2f}"
    if pin_name in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict[pin_name]

    pin = geant4.solid.Tubs(pin_name, 0, 1.3 - 2e-10, length, 0, 2 * math.pi, b.registry)
    pin = geant4.LogicalVolume(pin, b.materials.metal_copper, pin_name, b.registry)
    pin.pygeom_color_rgba = (0.72, 0.45, 0.2, 1)
    return pin


def _get_phbr_washer(thickness: float, b: core.InstrumentationData):
    if "phbr_washer" in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict["phbr_washer"]

    pin = geant4.solid.Tubs("phbr_washer", 1.4, 2.5, thickness, 0, 2 * math.pi, b.registry)
    pin = geant4.LogicalVolume(pin, b.materials.metal_phosphor_bronze, "phbr_washer", b.registry)
    pin.pygeom_color_rgba = (0.72, 0.5, 0.2, 1)
    return pin


def _get_phbr_spring(b: core.InstrumentationData):
    if "phbr_spring" in b.registry.logicalVolumeDict:
        return b.registry.logicalVolumeDict["phbr_spring"]

    spring = geant4.solid.Box("phbr_spring", 13, 0.9, 0.25, b.registry)
    spring = geant4.LogicalVolume(spring, b.materials.metal_phosphor_bronze, "phbr_spring", b.registry)
    spring.pygeom_color_rgba = (0.72, 0.5, 0.2, 1)
    return spring
