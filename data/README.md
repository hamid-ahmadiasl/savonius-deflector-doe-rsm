# Dataset: `design_table.csv`

## Provenance & License

This tidy CSV contains the 33 steady-state 2D CFD simulation runs (uniform inlet velocity $U_\infty = 4\,\text{m/s}$) used in:

> Ahmadi Asl, H., Farshneshani, K. S., & Soleimani, P. (2026). CFD-based design-space analysis of deflector parameters for driving-side flow control in a Savonius wind turbine using design of experiments and response surface methodology. *Wind Engineering*. https://doi.org/10.1177/0309524X261514304

- **Provenance:** Derived from the raw 4 m/s CFD results provided by the authors; every driving-side velocity response ($V_p$) matches Tables 3 and 4 of the published open-access paper verbatim (33/33 exact matches).
- **License:** Shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) consistent with the open-access article. Please cite the paper when reusing this dataset.
- **Scope:** Full ANSYS Fluent mesh and case/data files are not included in this repository.

## Structure (33 rows)

- **`factorial` (16 rows, Table 3):** Full-factorial design with $N \in \{5, 8, 9, 12\}$, $L/r \in \{1, 2\}$, $\theta \in \{30^\circ, 45^\circ\}$.
- **`rsm_supplementary` (17 rows, Table 4):** Augmented Box–Behnken-type design within $N \in \{5, 7, 9\}$, $L/r \in \{1, 1.5, 2\}$, $\theta \in \{30^\circ, 37.5^\circ, 45^\circ\}$ (12 Box–Behnken edge midpoints + 4 axial-type points in $L/r$ and $\theta$ + 1 center point).

## Column Dictionary

| Column | Type | Units | Description |
|---|---|---|---|
| `design_block` | string | — | `factorial` (initial 16-run study) or `rsm_supplementary` (17-run RSM refinement) |
| `paper_table` | string | — | Corresponding table in the paper (`Table 3` or `Table 4`) |
| `paper_run` | int | — | Run index within `paper_table` |
| `N` | int | — | Number of external deflectors |
| `L_over_r` | float | — | Normalized deflector length ($L/r$, rotor radius $r = 500\,\text{mm}$) |
| `theta_deg` | float | deg | Deflector installation angle relative to the local radial direction |
| `v_pos_center_ms` | float | m/s | Local velocity at the driving-side center sampling point |
| `v_pos_edge_ms` | float | m/s | Local velocity at the driving-side edge sampling point |
| `v_neg_center_ms` | float | m/s | Local velocity at the returning-side center sampling point |
| `v_neg_edge_ms` | float | m/s | Local velocity at the returning-side edge sampling point |
| `Vp_ms` | float | m/s | Primary response: mean driving-side velocity, $(v_{\text{pos,center}} + v_{\text{pos,edge}})/2$ |
| `Vn_ms` | float | m/s | Secondary response: mean returning-side velocity, $(v_{\text{neg,center}} + v_{\text{neg,edge}})/2$ |
| `delta_V_ms` | float | m/s | Secondary response: local velocity difference, $\Delta V = V_p - V_n$ |
