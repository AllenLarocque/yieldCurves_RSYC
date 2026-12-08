# yieldCurves_RSYC

A [SpaDES](https://spades.predictiveecology.org) module that provides yield curves from
[RSYC](https://ptompalski.github.io/RSYC/), the national remote-sensing yield curves for Canada
(Tompalski et al.), as the shared `yieldCurves` table of
[integrationSchemas](https://github.com/AllenLarocque/integrationSchemas) (`yieldCurvesColumns()`),
so a harvest planner (ws3) can plan with them while LandR grows the forest. It reads RSYC's
national curves from the installed package's own table (`RSYC::RSYC_models`, RSYC 0.2.0, model
release `v20260923`) and converts total volume to merchantable volume with Boudewyn et al. (2007)
Appendix 6 Table 14 through
[CanadaForestAllometry](https://github.com/ptompalski/CanadaForestAllometry).

**Status (0.2.1):** the `init` event publishes the curves, their provenance, the fallback rule and
a stand classifier for standInventory_LandR, from the study area's RSYC ecodistricts (RSYC's own
boundary file, through `prepInputs()`) and the LandR species.

## What init does

Init runs at priority 1, before standInventory_LandR's first build; put this module before
standInventory_LandR in the module list.

1. `rsycSiteLayer()`: each cell of `pixelGroupMap` gets its RSYC ecodistrict (below).
2. `rsycYieldCurves()` for every ecodistrict of the cells with data × every species of
   `species$speciesCode` → `yieldCurves` and `rsycCurveProvenance` (also written to
   `outputPath(sim)/rsycCurveProvenance.csv`). Cached (`reproducible::Cache`, `cachePath(sim)`),
   keyed on RSYC's version, CanadaForestAllometry's commit (the one `conversion` names; its version
   if not installed from GitHub) and the module version.
3. `curveFallbacks` = `makeCurveFallbacksRSYC(crosswalk)`; `standClassifier` =
   `makeRsycClassifier(site)`.

`.useCache` is `FALSE` by default: init returns functions, which are not cached; the
rasterisation and the curves are cached inside it.

### Ecodistricts (`rsycPrepEcodistricts()`, `rsycSiteLayer()`)

The boundaries are the layer `ecodistricts` of RSYC's `RSYC_ecostrat.gpkg` (release `ecostrat-v2`,
<https://github.com/ptompalski/RSYC/releases/download/ecostrat-v2/RSYC_ecostrat.gpkg>, EPSG:3978,
672 ecodistricts in the 12 forested ecozones, ID column `ecodistrict_id`; layers `ecozones`,
`ecoprovinces`, `ecoregions` and `ecodistricts`). When `rsycEcodistricts` is not supplied,
`.inputObjects` reads it with `prepInputs()` into `inputPath(sim)` and checks the file's SHA-256
against the pinned `e425818f3c1db682f21a6eec6bebf4397761db46b08b13b8c4d3c780dc0d87a4` (on a
mismatch, init stops; with a shared input folder, the shared copy must be replaced by its owner).

Each cell takes the ecodistrict covering most of it (5 × 5 sub-cells per cell, the largest-overlap
rasterisation of yieldCurves_FEMIC's `femicRasteriseSite()`, copied). Cells with data (non-NA pixel
group) that lie in no ecodistrict (an ecozone RSYC does not cover, edge cells) take the study area's
most common ecodistrict (ties: the smaller ID), with a message giving their number, so no stand with
a leading species is left without a curve. Curves are built only for the ecodistricts of cells with
data, so a cell without data at init keeps its own ecodistrict when that ecodistrict holds at least
one cell with data, and otherwise (in no polygon, or in an ecodistrict without a cell with data)
takes the study area's most common ecodistrict: a cell that gains a pixel group later always has a
curve. Overlap is counted in sub-cells, each going to the polygon holding its centre: equal counts
go to the smaller ID; a sub-cell whose centre lies exactly on an edge goes to one side as
`terra::rasterize()` decides, so a cell split exactly down its middle is not a tie (15 sub-cells
against 10). The polygons must have one row per ecodistrict, with whole-number IDs (init stops
otherwise). The rasterisation is cached on the raster's geometry, the polygons and their CRS, and
the module version.

### Stand classifier (`makeRsycClassifier()`)

`standClassifier(standInventory, cohortData, pixelGroupMap)`, as standInventory_LandR expects
(same rows and columns, `stratum` and `curveID` filled):

| Column | Value |
|---|---|
| `stratum` | `<ecodistrict_id>\|<speciesCode>`, e.g. `962\|Pice_mar` |
| `curveID` | `RSYC\|<ecodistrict_id>\|<speciesCode>`, e.g. `RSYC\|962\|Pice_mar` |

Per pixel, as yieldCurves_FEMIC's classifier does with the BEC zone: the ecodistrict is the
pixel's own cell's, so a pixel group spanning two ecodistricts gets two curveIDs (ws3 splits stands
by curveID). The species is the inventory's `leadingSpecies`, which standInventory_LandR derives
from the cohorts at each build, so a stand's curve follows succession. Rows without a leading
species get `NA`. The classifier stops if `pixelGroupMap` is not on the grid (CRS, extent, rows,
columns) the ecodistricts were rasterised to at init. A species planted later, not in `species`, has no published curve; ws3's
`resolveCurves()` then uses `curveFallbacks`.

## The yield curves

`rsycYieldCurves(ecodistrictIDs, speciesCode, crosswalk, jurisdiction, maxCurveAge, holdAfterAge)`
builds one curve for every (RSYC ecodistrict) x (LandR species), one row per curve and age
`0..maxCurveAge`, ordered by ecodistrict, species and age, validated with
`integrationSchemas::validateYieldCurves()`.

| Column | Value |
|---|---|
| `curveID` | `RSYC\|<ecodistrict_id>\|<speciesCode>`, e.g. `RSYC\|962\|Pice_mar` |
| `age` | `0..maxCurveAge` (default 300) |
| `biomass` | RSYC `agb` curve, aboveground biomass (Mg/ha) |
| `volumeTotal` | RSYC `volume` curve, total stem volume (m³/ha) |
| `volume` | merchantable volume (m³/ha) from `volumeTotal`, Boudewyn Table 14; 0 below the table's `volmin` |
| `source` | `RSYC <package version> / <model_version>`, today `RSYC 0.2.0 / v20260923` |
| `native` | `volumeTotal` |
| `conversion` | `Boudewyn2007 App6 T14 / CanadaForestAllometry@953d980`; where Table 14 lacks the genus, followed by e.g. `; GENH for MB/5/BETU (no Table 14 row)` |
| `utilisation` | `CanFI/<jurisdiction>`, e.g. `CanFI/BC`, as biomass_yieldTablesWS3 records its Boudewyn curves |
| `volumeBasis` | `unknown` (Boudewyn's gross/net basis is not settled) |

Each curve is RSYC's `b1 * exp(-b4 * age) * (1 - exp(-b2 * age))^b3` (`rsycPredict()`, equal to
`RSYC::predict_rsyc()`). RSYC fits ages 1-150; at ages beyond `holdAfterAge` (default 150) every
value is held at its `holdAfterAge` value.

### Which RSYC curve (`rsycSelectModels()`)

National curves only (`scale == "national"`, as `RSYC::predict_rsyc()`); RSYC's 150 km tiles are
not used. Per response: for each ecodistrict and species, the curve is chosen separately for `agb`
and for `volume` (each from the finest curve RSYC has for it; e.g. TSUG.MER has volume curves only, so
a `Tsug_mer` curve takes its volume from the species curve and its biomass from the `coniferous`
curve), the first found in this order:

1. step `species`: the species' RSYC code at the ecodistrict, then its ecoregion, ecoprovince,
   ecozone;
2. step `group`: its group curve (`coniferous` for LandR Type Conifer, `broadleaf` for Deciduous) at
   the same four levels;
3. step `generic`: RSYC's `generic` curve at the same four levels.

An ecodistrict's ecoregion, ecoprovince and ecozone come from RSYC's own ecodistrict rows, which
carry their parents' IDs. Where RSYC splits an ecozone in two (e.g. `Boreal Shield East` and
`Boreal Shield West`, both ecozone 6), the ecozone curve is the one of the ecodistrict's own part.
An ecodistrict that RSYC has no national ecodistrict curve for stops, naming it.

`rsycYieldCurves()` also returns the `provenance` table (`curveID`, `response`, `model_id`,
`strata_level`, `step`, `conversionGenus`), one row per curve and response; the module publishes it
as `rsycCurveProvenance`. `conversionGenus` is the Table 14 genus the volume was converted with
(below; `NA` on the `agb` rows).

### Merchantable volume (`rsycMerchVolume()`)

`CanadaForestAllometry::vol_total_to_merchantable()` with Table 14's row for the jurisdiction
(parameter `jurisdiction`), the ecodistrict's numeric ecozone and a genus: the requested species'
genus for `species` and `generic` curves, `GENC` (conifer) or `GENH` (broadleaf) for `group` curves.
Table 14 reads only the genus, so the genus is passed as `<GENUS>.SPP` (e.g. `PICE.SPP`,
`GENC.SPP`), the genus form that the package's species-code standardisation accepts. Below Table 14's
`volmin` the function would extrapolate (with a warning); here merchantable volume is 0 there
instead, so `volume` never exceeds `volumeTotal`. Where Table 14 has the coefficients but no
`volmin` (a few rows, e.g. ON / ecozone 6 / THUJ), the conversion is used without a threshold.

Where Table 14 has no row for the (jurisdiction, ecozone, genus), the curve converts with the
generic genus of the species' group for the same jurisdiction and ecozone (`GENC` for conifers,
`GENH` for broadleaves), so that a gap does not stop init for an ecodistrict × species pair that may
hold no stand. The substitution is recorded in `rsycCurveProvenance$conversionGenus`, appended to
the curve's `conversion` and reported in a message. Init stops only when the generic row is missing
too, naming every such combination (e.g. `BC/1/PICE (nor BC/1/GENC)`). For BC, RSYC's national
curves hit no gap in ecozones 4, 9, 12 and 14 (where RSYC has no species curve, e.g. `THUJ.PLI` in
ecozone 9, the group curve already converts with `GENC`); among all national ecodistricts, the
substitution applies to e.g. MB / ecozone 5 / BETU (converted with `GENH`), while AB / ecozone 14 /
THUJ and TSUG stop, since AB has no `GENC` row there.

### Species crosswalk

`data/speciesCrosswalk.csv`: `speciesCode` (LandR), `rsycSpecies` (RSYC species code, blank if RSYC
has none), `group` (`coniferous`, `broadleaf`, or blank). Built once from
`LandR::sppEquivalencies_CA` by `data-raw/speciesCrosswalk.R`: the NFI code becomes
`GENUS.SPECIES` (upper case, first two parts), kept where it is one of RSYC's species codes; LandR
`Type` gives the group. The hybrid `Pice_eng_gla` is mapped by hand to `PICE.GLA`; `Pice_eng` is
`PICE.ENG`. A species without an RSYC code goes to its group curve. A species not in the crosswalk,
or with neither an RSYC code nor a group (e.g. `Malu_syl`), stops, naming it.

### Fallbacks (`curveFallbacksRSYC()`, `makeCurveFallbacksRSYC()`)

Every requested species already has a curve in every ecodistrict (down to RSYC's generic curve,
converted for that species), so a curve ID is missing only for a species that was not requested
(e.g. planted later) or an ecodistrict outside the study area. Its candidates, for
`integrationSchemas::resolveCurves(fallbacks = )`: the curves of the same ecodistrict whose species
is in the same group, alphabetically (reason `"group"`); then `resolveCurves()`'s generic rule.
`makeCurveFallbacksRSYC(crosswalk)` gives the `function(curveID, available)` to publish.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `jurisdiction` | `"BC"` | jurisdiction whose Table 14 rows convert total to merchantable volume (the group's generic genus where a genus has no row) |
| `maxCurveAge` | `300L` | oldest curve age |
| `holdAfterAge` | `150L` | values beyond this age are held at their value at this age |
| `.useCache` | `FALSE` | event caching (not used: init caches the rasterisation and curves itself) |

## Outputs

| Object | Class | Content |
|---|---|---|
| `yieldCurves` | `data.table` | the curves (above) |
| `rsycCurveProvenance` | `data.table` | the RSYC model, level and step behind each curve and response, and the Table 14 genus of the volume conversion |
| `curveFallbacks` | `function` | `function(curveID, available)` (`makeCurveFallbacksRSYC()`) |
| `standClassifier` | `function` | stand classifier for standInventory_LandR (`makeRsycClassifier()`) |

## Inputs

| Object | Class | Content |
|---|---|---|
| `pixelGroupMap` | `SpatRaster` | LandR pixel groups: the geometry for the ecodistricts; cells with data give the study area |
| `species` | `data.table` | LandR species table; one curve per `speciesCode` per ecodistrict |
| `rsycEcodistricts` | `SpatVector` | RSYC ecodistrict polygons (`ecodistrict_id`); default from `prepInputs()` (above) |

## Attribution and licences

The yield curves are RSYC's, by Piotr Tompalski and colleagues at Natural Resources Canada, Canadian
Forest Service (R package RSYC, GPL (>= 3); © His Majesty the King in Right of Canada, as represented
by the Minister of Natural Resources Canada). Please cite RSYC and Tompalski et al. (2025, 2024) when
using them (`citation.bib`). The total-to-merchantable conversion is Boudewyn et al. (2007),
Appendix 6 Table 14, as implemented in CanadaForestAllometry (Tompalski et al., LGPL (>= 3)).
RSYC's ecological strata (ecozones, ecoprovinces, ecoregions, ecodistricts) are those of the National
Ecological Framework for Canada. Contains information licensed under the Open Government Licence –
Canada (<https://open.canada.ca/en/open-government-licence-canada>).

This module is licensed under the GNU General Public Licence, version 3 (`LICENSE`).

## Tests

Offline, from RSYC's own table and a fixture GeoPackage of three toy ecodistricts
(`tests/testthat/fixtures/ecostrat_toy.gpkg`, built by `fixtures/make-ecostrat.R`, with the real
file's layer name, ID column and CRS). Nothing is downloaded; no test reads or writes the shared
input folder (see `tests/testthat/helper-isolation.R`):

```sh
R_LIBS_USER= Rscript --vanilla \
  -e ".libPaths(c('~/.local/share/R/yieldslot-dev/packages', '~/.local/share/R/harvestIntegration/packages/x86_64-pc-linux-gnu/4.5', '/workspace/WS3_LandR/packages'))" \
  -e 'testthat::test_dir("tests/testthat")'
```

The libraries must hold RSYC 0.2.0, CanadaForestAllometry (commit 953d980), integrationSchemas,
LandR, data.table, SpaDES.core, reproducible, terra, sf, digest, withr and testthat (in this container the first library holds the
first three, the second the rest except testthat, which is read from the third). The module is not a
package, so `testthat::test_local()` does not apply.
