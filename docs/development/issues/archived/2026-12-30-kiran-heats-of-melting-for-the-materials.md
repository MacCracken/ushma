# Heats of melting and boiling for the materials, and water as ice and as steam

**Status:** repaired in 2.1.1, 2026-12-31.
**Placement:** unpinned.
**Discovered:** 2026-12-30, by kiran, letting things melt in a game (its phase 10.1).
**Severity:** Low. The points are there, and only what it takes to get past them is missing.
**Affects:** ushma 2.1.0.
**Needed by:** nobody in particular. kiran 2.0.0 brings the numbers itself (`UPSTREAM(L64)` in `src/heat.cyr` and `src/dynamics.cyr`).

## Summary

1. `UsMaterial` has a melting and a boiling point for copper, aluminum, iron and steel, and no heat for either. The heats of `UsSubstance` are those of water and seven other substances, none of them a metal.
2. The material water has the numbers of the liquid at all temperatures. As ice it takes half the heat and conducts it four times as well.

## What kiran uses

| | melting, J/kg | boiling, J/kg | from |
|---|---|---|---|
| copper | 203,000 | 4,730,000 | 12.93 and 300.4 kJ/mol, CRC Handbook |
| aluminum | 400,000 | 10,900,000 | 10.79 and 294 kJ/mol |
| iron, and steel by it | 247,000 | 6,090,000 | 13.81 and 340 kJ/mol |

| water as | J/(kg K) | W/(m K) | from |
|---|---|---|---|
| ice at 0 °C | 2,100 | 2.215 | Lienhard, A Heat Transfer Textbook |
| steam at 100 °C and 1 atm | 2,080 | 0.0246 | NIST Chemistry WebBook |

## What would do

Two more fields in `UsMaterial`, 0 for what has no such point, and presets for ice and steam beside water. New fields at the end leave what there is as it is.

## Repaired

By four functions, `us_material_latent_heat_fusion(i)`, `us_material_latent_heat_vaporization(i)`, `us_material_ice(&m)` and
`us_material_steam(&m)` in `src/material.cyr`, whose comments name every source. Two more fields in `UsMaterial` would not have left
what there is as it is: vanaspati, dravya and badal fill the record field by field, fresh structs are not zeroed in Cyrius, and
their materials would have had heats of whatever was in memory.

The CRC Handbook could not be opened, so the metals' heats are the NIST-JANAF tables' (janaf.nist.gov). They differ from the
ones above:

| | melting, J/kg | boiling, J/kg | from |
|---|---|---|---|
| copper | 207,000 (was 203,000) | 4,730,000 | 13.138 and 300.677 kJ/mol |
| aluminum | 397,000 (was 400,000) | 10,900,000 | 10.711 and 294.002 kJ/mol |
| iron, and steel by it | 247,000 | 6,260,000 (was 6,090,000) | 13.807 and 349.585 kJ/mol |

Ice is as above. Steam conducts 0.02509 W/(m·K), not 0.0246, in the table of the same textbook.
