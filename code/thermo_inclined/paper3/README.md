# Paper 3 — single-dip shape comparison

Run from the repository root, on a separate working copy of branch `paper3-shapes` if preserving the existing Paper 3 output snapshots. Set Python dependencies: NumPy, SciPy, Matplotlib; optional scikit-fem for the independent FEM adapter. The historical wp3/wp4 code is imported unchanged.

```sh
python code/thermo_inclined/paper3/shapes.py
python code/thermo_inclined/paper3/study.py pilot
python code/thermo_inclined/paper3/sensitivity_extra.py
python code/thermo_inclined/paper3/flat_check.py
python code/thermo_inclined/paper3/study.py sweep --lo 2 --hi 42 --step 2
python code/thermo_inclined/paper3/wide_checks.py
python code/thermo_inclined/paper3/verify_jump.py
python code/thermo_inclined/paper3/summarise.py
python code/thermo_inclined/paper3/mesh_figure.py
```

All of the commands above were run in the present task using locally staged source copies of the exact parent commit. They create the CSV/JSON/SVG files in `out/`; the sweep additionally creates a local PNG. The full Git checkout was not possible because local DNS resolution failed; GitHub's connector created and pushed the branch and files instead. The local source copies were not a Git working tree. No existing numerical result was modified on the repository.

The independent FEM adapter is **NOT RUN** because scikit-fem was not available locally. Install it in an appropriate environment; start with one short case, confirm the Bloch mode matches, then refine horizontal and vertical meshes and vary elliptic edge grading. Example (not run):
```sh
python -m pip install scikit-fem
python code/thermo_inclined/paper3/independent_shapes.py parabolic 4 --hx 0.25
python code/thermo_inclined/paper3/independent_shapes.py triangular 4 --hx 0.25
python code/thermo_inclined/paper3/independent_shapes.py elliptic 4 --hx 0.25 --grade 2
```
Do not use this as independent evidence until it has run successfully and mode selections, geometry and discretisation have been checked. Larger FEM jobs may be memory intensive. Estimate the runtime from a pilot and obtain approval before any batch expected to exceed 20 minutes.

See [preregistration](../../../docs/30a_paper3_predictions.md) and [report](../../../docs/30_paper3_shapes_report.md). The supplied outputs are a local numerical study for set A, not experimental data or global optima.
