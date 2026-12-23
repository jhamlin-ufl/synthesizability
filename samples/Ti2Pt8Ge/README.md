# Ti2Pt8Ge

Table 1 row 22, candidate list B. Discussed in the Supplement, Sec. S8, under Ti2Pt8Ge.

Outcome: TiPt3 (L1_2) and MnP-type PtGe after anneal; on-hull structure absent

Category: Multiphase, on-hull structure not formed (probable). Not previously reported.

P_disorder = 0.26. Database structures below the hull that are dynamically stable (MatterSim): 1 of 1.

## Buttons

Each folder in `buttons/` holds the synthesis record (`SYNTHESIS`, `SYNTHESIS.txt`, `STATUS`) and the measured scans.

| Button | Role | Mass loss (%) | Scans |
|---|---|---|---|
| 0492 | target | 0.53 | `0492_HM_Ti2GePt8_annealed_ZB.txt` (Siemens D500, annealed 1000 C 1 week); `0492_HM_Ti2GePt8_circular.txt` (Siemens D500, as cast) |

Scan used: `buttons/0492/0492_HM_Ti2GePt8_annealed_ZB.txt` (Siemens D500, powder, zero-background Si plate, annealed 1000 C for one week).

## Fits

Each folder in `fits/` is one GSAS-II refinement: `fit.txt` (observed and calculated pattern), `summary.json`, the GSAS-II project `fit.gpx` (in `work/` for most fits), the starting CIFs in `start/`, and `command.txt` to rerun it (see `../README.md`).

| Folder | Role | Model | R_wp (%) |
|---|---|---|---|
| `0492_annealed_main` | main fit | Pt3Ti (L1_2) + PtGe (MnP type), annealed | 12.76 |
| `0492_annealed_plus_pred` | contrast | on-hull P4/mmm | 12.23 |
| `0492_annealed_no_PtGe` | contrast | Pt3Ti alone (no PtGe) | 19.21 |
| `0492_best` | best fit found to the as-cast scan | Pt-rich fcc-derived Ti3Pt7 type (bulk chunk) | 14.92 |
| `0492_pred` | contrast, as-cast scan | ordered on-hull P4/mmm alone | 22.47 |
| `0492_annealed_plus_pred_a0.980_c0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.980 x a and 0.985 x c of the computed cell | 12.81 |
| `0492_annealed_plus_pred_a0.980_c0.990` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.980 x a and 0.990 x c of the computed cell | 12.77 |
| `0492_annealed_plus_pred_a0.980_c0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.980 x a and 0.995 x c of the computed cell | 12.68 |
| `0492_annealed_plus_pred_a0.980_c1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.980 x a and 1.000 x c of the computed cell | 12.45 |
| `0492_annealed_plus_pred_a0.985_c0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.985 x a and 0.985 x c of the computed cell | 12.82 |
| `0492_annealed_plus_pred_a0.985_c0.990` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.985 x a and 0.990 x c of the computed cell | 12.78 |
| `0492_annealed_plus_pred_a0.985_c0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.985 x a and 0.995 x c of the computed cell | 12.64 |
| `0492_annealed_plus_pred_a0.985_c1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.985 x a and 1.000 x c of the computed cell | 12.54 |
| `0492_annealed_plus_pred_a0.990_c0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.990 x a and 0.985 x c of the computed cell | 12.31 |
| `0492_annealed_plus_pred_a0.990_c0.990` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.990 x a and 0.990 x c of the computed cell | 12.23 |
| `0492_annealed_plus_pred_a0.990_c0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.990 x a and 0.995 x c of the computed cell | 12.23 |
| `0492_annealed_plus_pred_a0.990_c1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.990 x a and 1.000 x c of the computed cell | 12.28 |
| `0492_annealed_plus_pred_a0.995_c0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.995 x a and 0.985 x c of the computed cell | 12.61 |
| `0492_annealed_plus_pred_a0.995_c0.990` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.995 x a and 0.990 x c of the computed cell | 12.33 |
| `0492_annealed_plus_pred_a0.995_c0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.995 x a and 0.995 x c of the computed cell | 12.20 |
| `0492_annealed_plus_pred_a0.995_c1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 0.995 x a and 1.000 x c of the computed cell | 12.30 |
| `0492_annealed_plus_pred_a1.000_c0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 1.000 x a and 0.985 x c of the computed cell | 12.65 |
| `0492_annealed_plus_pred_a1.000_c0.990` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 1.000 x a and 0.990 x c of the computed cell | 12.54 |
| `0492_annealed_plus_pred_a1.000_c0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 1.000 x a and 0.995 x c of the computed cell | 12.53 |
| `0492_annealed_plus_pred_a1.000_c1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit plus the predicted structure, started from 1.000 x a and 1.000 x c of the computed cell | 12.70 |

## Database entries

Chemical system Ge-Pt-Ti. The entries are kept per system and shared with the other targets in it:

- hull energies: `../../databases/snapshot/<database>/Ge-Pt-Ti.json` (oqmd_v1.7, mp, alexandria_pbe_2025.07.02, alexandria_pbesol_optimade), with the binary and elemental subsystems in the same folders
- predicted structure (the OQMD entry the target was chosen from): `../../databases/snapshot/structures/oqmd/Ti2GePt8_2149411.cif`
- search-match structures: `../../databases/searchmatch/<source>/Ge-Pt-Ti/` (oqmd_ternary_phases, mp_ternary_phases, alexandria_pbe_ternary_phases, cod)
