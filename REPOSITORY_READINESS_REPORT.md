# Repository readiness report

**v1.0.0 is ready for local handoff and private GitHub setup when authorized.** The author has approved manuscript v7 and its scientific contents. The code and aggregate-data snapshot underwent static validation and has not been independently reproduced end to end.

## Verified in this snapshot

- All 35 Python files parsed without execution. The GEO downloader passed Bash syntax checking. The staged import inventory and path checks are available in STATIC_DEPENDENCY_CHECK.csv.
- All 115 aggregate and definition CSVs matched the source SHA-256 checksums. File types, headers and cells were screened for patient or sample records, individual expression and linked input material. The staged payload contains no raw datasets, individual profiles, patient-level clinical files, full workbook or restricted third-party archives. Pattern scans found no common credential markers, personal email addresses or machine-specific absolute paths in the staged files. Depositor column-label literals for frozen preprocessing exceptions remain in source code.
- The [portability ledger](PORTABILITY_CHANGES.csv) records changes to run-time I/O and documentation links. Assembly builders use configurable paths. No additional analytical edit was necessary during finalization.
- The UNIFI endpoint verification, relevant methods and audit records, and approved publication label mapping are included. Original scripts and numerical outputs remained unchanged. No figures or manuscript files were edited.
- The SHA-256 manifest covers every tracked payload file except the manifest itself. Git tracks the exact snapshot separately. The repository has no configured remote.

## Remaining decisions and reproducibility limits

- Before **public** distribution, approve the code license and replace the provisional citation with the approved author and bibliographic record. If adding data, the full workbook, figure files or third-party assets later, review permissions and disclosure for those files separately.
- A complete independent run still requires authorized or missing inputs, verified software versions, and missing final assembly provenance. Those limits are described in [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). The archived v5 figure and PDF evidence does not verify the author's manually refined v7 typography. That limitation does not alter the approved scientific contents or prevent this local handoff.

No analysis, regression suite, graphical rebuild, external upload or publication was initiated.
