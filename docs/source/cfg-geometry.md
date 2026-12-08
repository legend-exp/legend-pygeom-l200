# Geometry options

geometry options are both available in the CLI interface and the config file
interface. Provided CLI options override the values from the config file.

:::{important}

Always use `fiber_modules: detailed` (in the config file) or
`--fiber-modules detailed` (on CLI) for optical simulations.

**The simplified geometry has a different (and certainly wrong) light-guiding
efficiency** - it is only suitable for visualisation or simulations not
requiring full optical physics.

:::

example config (not the default values!):

```yaml
# select parts of the geometry to be built.
assemblies:
  - fibers
  - strings

# Select the fiber shroud model, either coarse segments or single fibers.
fiber_modules: detailed # or "segmented"

# If true, build from public testdata only.
public_geom: false

# if false, replace all asymmetric HPGe detectors with symmetric variants.
# this might be necessary to have better post-processing support.
allow_cylindrical_asymmetry: false
```

## Assemblies

The list of assemblies provided in the `assemblies` config option or the
`--assemblies` CLI option can be either:

- a list of assemblies to build: `strings,calibration` will build the argon
  cryostat (this is always bullt), the HPGe strings and the calibration system
  only.
- a list of operations modifying the default assembly list: `+watertank` will
  build all default assemblies (i.e. the argon cryostat and anything in it), and
  dd also the muon veto watertank.

Specifying assemblies in the config file works similarly, but requires the list
to be passed as an actual JSON/YAML list instead of a comma-delimited string.

Supported assembly options are:

- `strings` (the whole HPGe array)
- `fibers` (fiber modules and holding structure)
- `calibration` (calibration tubes and sources, if any
  {doc}`have been configured <cfg-calibration>`))
- `top` (copper top plate)
- `wlsr` (wavelength-shifting reflector in the center of the cryostat)
- `watertank` (water Čerenkov muon veto, off by default)

The cryostat and LAr volumes are always part of the output.

:::{warning}

Adding the watertank changes the global coordinate system's origin.

:::

## HPGe microshrouds

PEN microshrouds around single HPGe detectors can be added in addition to the
nylon minishrouds, which are unchanged: each microshroud sits inside the copper
rods of its string, and therefore inside the string's minishroud.

The microshrouds are enabled with the `hpge_microshrouds` option in the config
file (they are not part of any deployment):

```yaml
hpge_microshrouds:
  # "all" or a list of detector names, e.g. [V99000A, B99000A]
  detectors: all
  # gap between the detector side and the cylinder (default: 2 mm, > 0.05 mm)
  gap_in_mm: 2.0
  # gap between the detector top and the top face (default: 2 mm, > 0.05 mm)
  top_gap_in_mm: 2.0
  # thickness of the PEN film (default: 75 µm)
  thickness_in_mm: 0.075
  # remage detector uid of all microshrouds (default: 10030)
  uid: 10030
```

Each microshroud consists of a bottom film lying on the PEN baseplate (with
cut-outs for the insulator flaps), a cylinder around the detector and a top face
above the detector. No other part of the detector unit is moved.

- The cylinder radius is reduced (with a warning) if the requested gap does not
  fit inside the copper rods and the vertical flat cables. The top gap is
  reduced (with a warning) if it does not fit below the detector unit above.
  Both gaps must be larger than 0.05 mm, the clearance kept to the other parts;
  an error is raised if there is not even that much room.
- The cylinder walls are notched where the insulators cross them, and the top
  face is notched where it crosses the flaps of top insulators.
- Microshrouds around PPC detectors are not implemented. With `detectors: all`,
  PPCs are skipped with a warning.
