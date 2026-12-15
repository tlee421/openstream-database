# Obstructed Annular Flow Study
### Source: https://doi.org/10.1016/j.ijheatmasstransfer.2025.127424
## Abstract
This report presents obstructed annular two phase flow data for R245fa in rectangular channels.

## Data
Source workbook: `+data/Obstructed_Annular_Flow_Data.xlsx`, sheet "Joes Data".
`Obstruction.data.convertExcelToXml()` converts it to `+src/Obstruction.xml`
(and runs `Obstruction.data.detectDryout` to add the dryout fields).

120 runs: 15 parameter sets (PARAM01-15), 4 runs each (`_01` is unheated),
with two obstruction sizes:
- `PARAMxx_yy_S`: small obstruction, 1.25 mm diameter
- `PARAMxx_yy_L`: large obstruction, 2.5 mm diameter

The following measurements were taken for all test runs and are included in the Obstruction.xml dataset:
- Pre obstruction film thickness
- Post obstruction film thickness
- 5 exterior wall centerline temperature measurements, and the dry wake width at each

## Axial location convention
All locations are absolute positions from the channel inlet [m] (the same
reference as the solver's `Z`):

| XML field                | Meaning                                   | Value                      |
|--------------------------|-------------------------------------------|----------------------------|
| `ObstructionZLocation`   | obstruction center (= `obsRLocation(1)*Length`) | 0.42                 |
| `PreObsFTMeasZLocation`  | upstream film thickness measurement       | 0.403                      |
| `PostObsFTMeasZLocation` | downstream film thickness measurement     | 0.435 (S), 0.4375 (L)      |
| `TempMeasZLocation`      | thermocouples (one per entry of `Temps`)  | 0.46, 0.47, 0.48, 0.49, 0.50 |

`DryoutZLower`/`DryoutZUpper` (from `detectDryout`) use the same reference;
when the first TC is dry the lower bound is the obstruction center.
