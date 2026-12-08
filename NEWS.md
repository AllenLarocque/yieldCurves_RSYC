# yieldCurves_RSYC 0.2.1

Fixes from the final review of plan 3 (yield-curve slot, RSYC curve source).

- Table 14 gaps: where Boudewyn Table 14 has no row for (jurisdiction, ecozone, genus), the volume
  converts with the generic genus of the species' group (GENC, GENH) for the same jurisdiction and
  ecozone, instead of stopping init. Recorded in the new provenance column `conversionGenus`, in
  the curve's `conversion` and in a message; init stops only when the generic row is missing too.
- Site-layer cache: the key now holds the ecodistrict polygons' CRS (the SpatVector digest
  ignored it, so a warm cache could return the assignment made for another CRS).
- Cells without data at init keep their own ecodistrict when it holds at least one cell with data;
  only cells in no polygon, or in an ecodistrict without data, take the study area's default.
- Curve cache: keyed on CanadaForestAllometry's commit (as `conversion` names it), not its version.
- Largest-overlap tie rule documented as it is (equal sub-cell counts: smaller ID; a sub-cell
  centre on an edge goes to one side as `terra::rasterize()` decides) and pinned by tests.
- `rsycCurveProvenance.csv` writes missing values as `NA`.

# yieldCurves_RSYC 0.2.0

Ecodistrict site layer, stand classifier and init wiring (#4).

# yieldCurves_RSYC 0.1.0

RSYC national curves to `yieldCurves`, Table 14 conversion, provenance and fallbacks (#3).
