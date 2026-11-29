# harvestConstraints_BC

A [SpaDES](https://spades.predictiveecology.org) module that builds the British
Columbia land base that harvest planners share, in the schemas of
[integrationSchemas](https://github.com/AllenLarocque/integrationSchemas):

- `sim$thlb`: the timber harvesting land base, a 1/NA `SpatRaster`
  (`integrationSchemas::validateThlb()`);
- `sim$harvestConstraints`: harvest-constraint zones (1/NA layers) and one rule
  per zone (`integrationSchemas::validateHarvestConstraints()`).

Everything is built once, in `init`. The module loads after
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
| `ungulateWinterRange_<SPECIES_1>` | other UWR polygons, one zone per species in `uwrConditionalRotation` (others dropped) | `minAge = uwrConditionalRotation[SPECIES_1]` | wildlife |
| `visualQuality_P` | VLI, `REC_EVQO_CODE == "P"` | `noHarvest` | visual |
| `visualQuality_<class>` | VLI, each class in `names(vqoMaxDisturbed)` | `maxShareBelowAge`: `maxShare = vqoMaxDisturbed[[class]]`, `belowAge` = median green-up age at `vegHeight` | visual |
| `communityWatershed` | `WHSE_WATER_MANAGEMENT.WLS_COMMUNITY_WS_PUB_SVW` | `maxShareBelowAge`: `maxShare = cwMaxDisturbed`, `belowAge` = median green-up age at `cwHeight` | watershed |
| `oldGrowthDeferral` | `WHSE_FOREST_VEGETATION.OGSR_PRIORITY_DEF_AREA_CUR_SP`, only with `includeDeferrals` | `noHarvest` | deferral |

The median green-up age is taken over the zone's pixels from
`timberSupply::greenupAge()`, the same median that
`timberSupply::classRotation()` divides by the share. When no pixel of a zone
has a green-up age, the rule cannot be set: the zone is dropped and a message
names it. Characters other than letters, digits, `.`, `_` and `-` in a
`SPECIES_1` code are replaced by `_` in the zone name.

The rules are kept as area shares: "at most `maxShare` of the zone younger than
`belowAge`". Each planner translates them its own way (a rotation age, a
zone-level cap, a model constraint).

## THLB

Inside the coverage of a published official THLB (TSAs, and the TFLs in
`availableTFLs`), pixels are marked from the official THLB fraction; elsewhere
a pixel is THLB if its yield curve reaches `thlbMinB` g/m2 by `thlbAge`. The
coverage logic and the yield-curve rule are those of `timberSupply::thlbBC()`.

- `thlbMethod = "matchArea"` (default): per management unit, the
  `round(sum(fraction))` pixels with the highest fraction are THLB, plus every
  pixel tied at the cutoff, so the binary THLB area matches the unit's official
  area in the study area. Pixels with fraction 0 are never THLB. A pixel
  belongs to the first unit (TSAs, then TFLs) whose polygon covers its centre.
- `thlbMethod = "threshold"`: pixels with fraction >= `thlbMinFraction` are
  THLB; the raster is the one `timberSupply::thlbBC()` returns.

`thlbReport.csv` has one row per unit: `officialArea_ha` (sum of the official
polygons' `thlb_area_ha` inside the study area, polygons cut by the boundary
counted by their share of area inside; NA with a `note` when the downloaded
geodatabase cannot be read), `rasterisedArea_ha` (sum of fraction x pixel area),
`binaryArea_ha` (area marked from the official fraction) and `cutoff` (smallest
fraction marked). The official THLB is downloaded to `inputPath(sim)`.

## Outputs

With `.writeOutputs = TRUE` (default), in `outputPath(sim)`:
`harvestConstraintZones.tif` (one band per zone, named; not written when there
are no zones), `harvestConstraintRules.csv` and `thlbReport.csv`.

## Parameters

From PredictiveEcology's `harvestConstraintsBC` (same names, defaults and
ranges): `greenupShare`, `minMaxB`, `vegHeight`, `vqoMaxDisturbed`, `cwHeight`,
`cwMaxDisturbed`, `uwrConditionalRotation`, `includeDeferrals`, `verbose`.
From its `thlbBC` (prefixed): `thlbAge` (160), `thlbMinB` (6000),
`thlbMinFraction` (0.5), `availableTFLs`. New: `thlbMethod` (`"matchArea"`),
`.writeOutputs` (TRUE).

## Differences from PE harvestConstraintsBC

| | PE `harvestConstraintsBC` (+ `thlbBC`) | this module |
|---|---|---|
| Output | `spatialConstraints`: one layer per constraint holding a rotation age (NA = no harvest, 0 = does not apply) | `harvestConstraints`: 1/NA zones plus a rule per zone |
| VQO, community watershed | rotation = median green-up age / maximum share | `maxShareBelowAge` with `belowAge` = the median and `maxShare` = the share |
| Ungulate winter range | one layer; overlapping polygons take the largest rotation | one `minAge` zone per species plus a no-harvest zone; where zones overlap, every rule applies, so the binding age is again the largest |
| Zone with no green-up age | layer value NA, then 0 (does not apply) | zone and rule dropped, with a message |
| THLB | separate module, fraction >= `minFraction` | built here; `"matchArea"` by default, `"threshold"` gives `thlbBC`'s raster |
| THLB download folder | `inputPath(sim)/THLB` | `inputPath(sim)` |
| Map outputs | `spatialConstraints.tif`, `spatialConstraintsMap.tif` | `harvestConstraintZones.tif`, `harvestConstraintRules.csv`, `thlbReport.csv` |

## Tests

`Rscript -e 'testthat::test_dir("tests/testthat")'`. The tests run offline:
timberSupply's `bcLayer`, `bcAdminPolys` and `thlbOfficialBC` are mocked in
its namespace.
