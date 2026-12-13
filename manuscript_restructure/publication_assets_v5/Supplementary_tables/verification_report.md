# Supplementary table nomenclature verification

The 78-sheet workbook was copied from the frozen v4 submission package after its SHA-256 matched the package manifest. The revised copy applies iFib-10, iFib-25, iFib-32 and genFib to publication-facing labels. IL11, Arijs-5 and Li-5 retain their names.

The edits cover display-name fields, visible signature-only result fields, membership and correlation-matrix labels, and selected explanatory text. Explicit internal and original signature names, analytical fields paired with separate display columns, model terms and covariance keys, frozen scoring-reference identifiers, and source paths retain their original labels. Historical qualifiers are preserved.

- **3,061 text cells revised across 45 worksheets.**
- **262,016 stored numerical cells verified unchanged** at their original coordinates, with their original XML values and precision.
- All 397,227 stored cell records were compared for types and attributes. An independent typed read matched all changes to the cell ledger.
- Five Excel table definitions were updated to mirror renamed worksheet headers. Column order, row order, formatting, filters, frozen panes, worksheet names and all other workbook parts were preserved.

No formulas, models or results were recalculated. The frozen workbook and the supplementary guide were preserved.

The exact cell changes are recorded in [cell_changes.csv](cell_changes.csv). Source and revised checksums and worksheet-by-worksheet verification counts are in [cell_level_verification.json](cell_level_verification.json).
