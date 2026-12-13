# Publication PDF export and font verification

## Figure 2 equivalence test passed

Inkscape 1.4 (e7c3feb1) exported the unchanged frozen Figure 2 SVG at 510.2362 × 634.9606 pt (180 × 224 mm). The local Inkscape build uses Cairo 1.18.0. The frozen Figure 2 PDF records Cairo 1.18.4.

The installed default environment resolved Arial first. That diagnostic was rejected because the frozen PDF embeds Arimo. A private Fontconfig configuration resolved the SVG stack to Arimo without editing the SVG or changing system settings. Direct use of the variable font produced a generic Cairo identifier for Bold. Static 400 and 700 instances of the installed Arimo 1.341 font yielded identifiable embedded Arimo Regular and Bold and passed the test. The frozen font revision is 1.33. Equivalence is based on the comparison below rather than identical font binaries or PDF bytes.

All 435 text spans matched in text, origin and colour. All 171 extracted drawing records and 6 raster objects matched, including colour-ramp image digests and placements. The dot-matrix artwork had the same geometry and colours. The 300 dpi visual review confirmed that the two panel E ellipses retain their transparency and visible overlap. MuPDF 1.28.2 rendered both PDFs at 2126 × 2646 px. Of 5,625,396 pixels, 115,512 differed at one or more RGB levels and only 38 differed by more than 16 levels. The residual was minor raster edge and glyph rendering variation, with no change in placement or composition. The PNGs and diagnostics remain outside the publication package.

## Revised figure checks

All 17 revised SVGs were exported unchanged. Font resolution used the frozen reference family for each figure. The Liberation Sans figures used the installed Regular and Bold faces. The DejaVu Sans figures used the matched 2.35 or 2.37 files. The [frozen-reference font inventory](figure_font_inventory.json), [Figure 2 test metrics](publication_pdf_test_metrics.json) and [batch QC data](publication_pdf_batch_qc.json) preserve the details.

For each revised PDF, canvas dimensions agreed with the frozen reference to within 0.02 pt, the expected fonts were embedded, and numerical labels matched the unchanged original re-export. The SVG text comparison separately verified numerical labels. Each original/revised comparison used the same font and renderer settings. Extracted paths and raster objects were identical within every pair, and at 300 dpi all changes were localized to the old and new label regions. The page-bound check found no clipped changed spans. Visual review of the exported figures and selected frozen-reference comparisons found no new layout problems. Different historical export engines can produce raster differences between the frozen PDFs and the unchanged SVG re-exports. Those differences are reported separately in the batch data.

| Figure | Embedded fonts | Pixels changed outside label regions | Numerical text |
|---|---|---:|---|
| Figure_2 | Arimo, Arimo-Bold | 0 | Unchanged |
| Figure_3 | Arimo, Arimo-Bold | 0 | Unchanged |
| Figure_4 | LiberationSans, LiberationSans-Bold | 0 | Unchanged |
| Figure_5 | Arimo, Arimo-Bold | 0 | Unchanged |
| Figure_6 | LiberationSans, LiberationSans-Bold | 0 | Unchanged |
| Figure_7 | Arimo, Arimo-Bold | 0 | Unchanged |
| Supplementary_Figure_S1 | Arimo, Arimo-Bold | 0 | Unchanged |
| Supplementary_Figure_S10 | DejaVuSans, DejaVuSans-Bold | 0 | Unchanged |
| Supplementary_Figure_S2 | Arimo, Arimo-Bold | 0 | Unchanged |
| Supplementary_Figure_S3 | Arimo, Arimo-Bold | 0 | Unchanged |
| Supplementary_Figure_S4 | DejaVuSans | 0 | Unchanged |
| Supplementary_Figure_S5 | Arimo | 0 | Unchanged |
| Supplementary_Figure_S6 | Arimo | 0 | Unchanged |
| Supplementary_Figure_S7a | Arimo | 0 | Unchanged |
| Supplementary_Figure_S7b | Arimo | 0 | Unchanged |
| Supplementary_Figure_S8 | Arimo, Arimo-Bold | 0 | Unchanged |
| Supplementary_Figure_S9 | Arimo | 0 | Unchanged |

Figure 1 SVG and PDF remain byte-identical to frozen v4. Figure 4A’s SVG group remains byte-identical and has zero pixel changes in the paired Inkscape exports. Against the historical Matplotlib PDF, the Figure 4A render had small renderer differences (6,249 of 1,664,658 pixels). The approved Figure 5C layout and its manually accepted overlap were retained.

No analytical scripts were run and no approved SVGs, original assets or supplementary table files were modified.
