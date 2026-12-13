# Environment notes

The original project requirements list NumPy, pandas, SciPy, statsmodels and Matplotlib. The staged source also imports openpyxl for workbook processing, h5py and anndata for Oxford H5AD inputs, and pytest for regression checks. Core acquisition requires Bash and curl. Table T1/T2 Excel formatting needs Node and an authorized @oai/artifact-tool dependency directory.

The inventory observed Python 3.15.2 in the main environment and Python 3.12 in the separate uv-managed H5AD environment. The main environment held NumPy 2.5.5, pandas 3.1.1, SciPy 1.18.1, statsmodels 0.15.0, Matplotlib 3.11.2 and openpyxl 3.1.5. The H5AD environment had pandas 3.1.2, h5py 3.16.0 and anndata 0.13.4. These are local observations, not the original execution lockfile. No environment was installed or tested here.

Frozen publication PDF metadata also record Matplotlib 3.10.8 and Inkscape 1.4 with Cairo 1.18.4 where applicable. The accepted v5 Inkscape export used Cairo 1.18.0, static Arimo Regular/Bold instances from installed Arimo 1.341, and the audited Liberation Sans and DejaVu Sans faces. See the included PDF verification report for the matching and rendering checks. Public release should record versioned font sources and exact environment material, without bundling unapproved fonts.
