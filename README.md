# harvestConstraints_BC

A [SpaDES](https://spades.predictiveecology.org) module that builds the British
Columbia land base that harvest planners share, in the schemas of
[integrationSchemas](https://github.com/AllenLarocque/integrationSchemas):

- `sim$thlb`: the timber harvesting land base, a 1/NA `SpatRaster`
  (`integrationSchemas::validateThlb()`);
- `sim$harvestConstraints`: harvest-constraint zones (1/NA layers) and one rule
  per zone (`integrationSchemas::validateHarvestConstraints()`).

Everything is built once, in `init`. The output files are written in a separate event (`writeOutputs`), so a run that takes `init` from the cache still writes them. The module loads after
`Biomass_yieldTables`, whose `yieldTablesCumulative` and `yieldTablesId` it
reads with `rasterToMatch`. Data come through
[timberSupply](https://github.com/PredictiveEcology/timberSupply) (BC Data
Catalogue layers and the official THLB downloads).

## Zones and rules

The layers and attribute filters are those of
`timberSupply::harvestConstraintsBC()`. Each zone is rasterized with
`timberSupply::rotationLayer()` (a constant field of 1) and masked to the study
area. A layer that is absent or covers no pixel adds no zone. `ruleID` is
`<zoneLayer>:<type>`; `source` is the catalogue layer name.

| zoneLayer | layer (filter) | rule | category |
|---|---|---|---|
| `protected` | `WHSE_TANTALIS.TA_PARK_ECORES_PA_SVW` | `noHarvest` | protected |
| `oldGrowthMgmtArea` | legal and non-legal OGMAs, combined | `noHarvest` | oldGrowth |
| `wildlifeHabitatNoHarvest` | WHA, `TIMBER_HARVEST_CODE == "NO HARVEST ZONE"` | `noHarvest` | wildlife |
| `ungulateWinterRange_noHarvest` | UWR, `TIMBER_HARVEST_CODE == "NO HARVEST ZONE"` | `noHarvest` | wildlife |
| `ungulateWinterRange_<SPECIES_1>` | other UWR polygons, one zone per species in `uwrConditionalRotation` (others dropped) | `rotation`, `rotationAge = uwrConditionalRotation[SPECIES_1]` | wildlife |
| `visualQuality_P` | VLI, `REC_EVQO_CODE == "P"` | `noHarvest` | visual |
| `visualQuality_<class>` | VLI, each class in `names(vqoMaxDisturbed)` | `maxShareBelowAge`: `maxShare = vqoMaxDisturbed[[class]]`, `belowAge` = median green-up age at `vegHeight` | visual |
| `communityWatershed` | `WHSE_WATER_MANAGEMENT.WLS_COMMUNITY_WS_PUB_SVW` | `maxShareBelowAge`: `maxShare = cwMaxDisturbed`, `belowAge` = median green-up age at `cwHeight` | watershed |
| `oldGrowthDeferral` | `WHSE_FOREST_VEGETATION.OGSR_PRIORITY_DEF_AREA_CUR_SP`, only with `includeDeferrals` | `noHarvest` | deferral |

The median green-up age is taken over the zone's pixels from
`timberSupply::greenupAge()`, the same median that
`timberSupply::classRotation()` divides by the share. When no pixel of a zone
has a green-up age, the rule cannot be set: the zone is dropped and a message
names it (whatever `verbose`). A share of 0 allows no young stands, so the
zone gets a `noHarvest` rule (`<zoneLayer>:noHarvest`, same category) instead.
Characters other than letters, digits, `.`, `_` and `-` in a
`SPECIES_1` code are replaced by `_` in the zone name; codes that would give
the same zone name stop the run.

The rules are kept as area shares: "at most `maxShare` of the zone younger than
`belowAge`". Each planner translates them its own way (a rotation age, a
zone-level cap, a model constraint).

## THLB

Inside the coverage of a published official THLB (TSAs, and the TFLs in
`availableTFLs`), pixels are marked from the official THLB fraction; elsewhere
a pixel is THLB if its yield curve reaches `thlbMinB` g/m2 by `thlbAge`. The
coverage logic and the yield-curve rule are those of `timberSupply::thlbBC()`.

- `thlbMethod = "matchArea"` (default): each unit (TSA, or TFL with a
  published THLB) is read on its own with
  `timberSupply::thlbOfficialBC(rasterToMatch, unit, destinationPath)`. Every
  covered cell belongs to exactly one unit: a cell inside a published-THLB TFL
  polygon (read or not) belongs to that TFL, any other covered cell to the TSA
  whose polygon covers it. Each unit ranks only its own cells, with its own
  fractions: the `round(sum(fraction))` cells with the highest fraction are
  THLB, plus every cell tied at the cutoff, so the binary THLB area matches the
  unit's official area in the study area. Cells with fraction 0 are never THLB.
  The units' marks are disjoint; their union is the official THLB.
- `thlbMethod = "threshold"`: pixels with fraction >= `thlbMinFraction` (one
  `thlbOfficialBC()` call for all units) are THLB; the raster is the one
  `timberSupply::thlbBC()` returns.

If a unit's official THLB cannot be downloaded or read, init stops with a
message naming the unit and the error (`thlbReadFailure = "stop"`, the
default), so a run never caches a THLB built on a fallback without asking for
it. With `thlbReadFailure = "yieldCurves"` the run goes on: that unit's report
row is NA with the error in `note`, and the cells it owns use the yield-curve
rule. A unit whose geodatabase has no polygon in the study
area's bounding box is not a failure: its fraction is 0 everywhere in its
coverage (as in the combined read), so its pixels are THLB only where 0
qualifies (`"threshold"` with `thlbMinFraction = 0`).

`thlbReport.csv` has one row per unit, from the unit's own fractions over the
cells it owns:
`officialArea_ha` (sum of the official polygons' `thlb_area_ha` inside the study
area, polygons across the boundary counted by their share of area inside;
polygons with NA `thlb_area_ha` dropped and noted; NA with a `note` when the
geodatabase cannot be read), `rasterisedArea_ha` (sum of fraction x cell area),
`binaryArea_ha` (area the unit marks), `cutoff` (smallest fraction it marks),
`targetCells` (`round(sum(fraction))`), `markedCells`, `tieOvershootCells`
(cells added by ties at the cutoff, `markedCells - targetCells`; NA under
`"threshold"`) and `note`. The report always uses per-unit reads, so
`"threshold"` rasterizes the official THLB twice. Areas are true cell areas on
the ground (`terra::cellSize(rasterToMatch, unit = "ha", transform = TRUE)`),
so a conformal grid such as Lambert Conformal Conic gives true hectares;
`rasterToMatch` must have a projected CRS in metres, possibly inside a compound
or bound CRS (the module stops on geographic, geocentric or foot-based ones).
The official THLB is downloaded to `inputPath(sim)/THLB`.

## Outputs

With `.writeOutputs = TRUE` (default), in `outputPath(sim)`:
`harvestConstraintZones.tif` (one band per zone, named; when there are no zones
it is not written and an older one is removed), `harvestConstraintRules.csv` and `thlbReport.csv`.

## Parameters

From PredictiveEcology's `harvestConstraintsBC` (same names, defaults and
ranges): `greenupShare`, `minMaxB`, `vegHeight`, `vqoMaxDisturbed`, `cwHeight`,
`cwMaxDisturbed`, `uwrConditionalRotation`, `includeDeferrals`, `verbose`.
From its `thlbBC` (prefixed): `thlbAge` (160), `thlbMinB` (6000),
`thlbMinFraction` (0.5), `availableTFLs`. New: `thlbMethod` (`"matchArea"`),
`thlbReadFailure` (`"stop"`; or `"yieldCurves"`), `.writeOutputs` (TRUE).

## Differences from PE harvestConstraintsBC

| | PE `harvestConstraintsBC` (+ `thlbBC`) | this module |
|---|---|---|
| Output | `spatialConstraints`: one layer per constraint holding a rotation age (NA = no harvest, 0 = does not apply) | `harvestConstraints`: 1/NA zones plus a rule per zone |
| VQO, community watershed | rotation = median green-up age / maximum share | `maxShareBelowAge` with `belowAge` = the median and `maxShare` = the share; a share of 0 is `noHarvest` |
| Ungulate winter range | one layer; overlapping polygons take the largest rotation | one `rotation` zone per species (`rotationAge`) plus a no-harvest zone; where zones overlap, every rule applies, so the binding rotation is again the largest |
| Zone with no green-up age | layer value NA, then 0 (does not apply) | zone and rule dropped, with a message |
| THLB | separate module, fraction >= `minFraction` | built here; `"matchArea"` by default, `"threshold"` gives `thlbBC`'s raster |
| Map outputs | `spatialConstraints.tif`, `spatialConstraintsMap.tif` | `harvestConstraintZones.tif`, `harvestConstraintRules.csv`, `thlbReport.csv` |

## Tests

`Rscript -e 'testthat::test_dir("tests/testthat")'`. The tests run offline:
timberSupply's `bcLayer`, `bcAdminPolys` and `thlbOfficialBC` are mocked in
its namespace.
