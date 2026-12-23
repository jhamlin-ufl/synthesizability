# Ti2Pt8Si

Table 1 row 24, candidate list B. Discussed in the Supplement, Sec. S8, under Ti2Pt8Si.

Outcome: TiPt5Si-type, TiPt3 and a third phase after anneal; the third phase, about 25 wt%, may be the on-hull structure

Category: Multiphase, on-hull structure not formed (probable); category 1 not excluded. Not previously reported.

P_disorder = 0.19. Database structures below the hull that are dynamically stable (MatterSim): 1 of 1.

## Buttons

Each folder in `buttons/` holds the synthesis record (`SYNTHESIS`, `SYNTHESIS.txt`, `STATUS`) and the measured scans.

| Button | Role | Mass loss (%) | Scans |
|---|---|---|---|
| 0494 | target | 0.44 | `0494_HM_Ti2SiPt8_annealed_ZB.txt` (Siemens D500, annealed 1000 C 1 week); `0494_HM_Ti2SiPt8.txt` (Siemens D500, as cast) |

Scan used: `buttons/0494/0494_HM_Ti2SiPt8_annealed_ZB.txt` (Siemens D500, powder, zero-background Si plate, annealed 1000 C for one week).

## Fits

Each folder in `fits/` is one GSAS-II refinement: `fit.txt` (observed and calculated pattern), `summary.json`, the GSAS-II project `fit.gpx` (in `work/` for most fits), the starting CIFs in `start/`, and `command.txt` to rerun it (see `../README.md`).

| Folder | Role | Model | R_wp (%) |
|---|---|---|---|
| `0494_annealed_main` | main fit | TiPt3 (L1_2) + TiSiPt5-type + predicted P4/mmm structure, annealed | 12.44 |
| `0494_annealed_no_third_phase` | contrast | without the third phase | 19.42 |
| `0494_annealed_mixed_TiSiPt` | contrast | predicted structure with Ti, Si and Pt mixed on all sites | 12.24 |
| `0494_FoR_hs` | best fit found to the as-cast scan | TiSiPt5-type + fcc-derived Ti-Pt | 7.86 |
| `0494_pred_alone` | contrast, as-cast scan | predicted Ti2Pt8Si alone | 25.18 |
| `0494_annealed_alt_Cmmm_SiPt5` | quoted in the Supplement text, not plotted | annealed scan: Cmmm Pt5Si in place of the third phase | 19.41 |
| `0494_annealed_alt_D024_TiPt3` | quoted in the Supplement text, not plotted | annealed scan: D0_24 TiPt3 in place of the third phase | 32.23 |
| `0494_annealed_alt_Immm_Ti2SiPt8` | quoted in the Supplement text, not plotted | annealed scan: Immm Ti2Pt8Si (Alexandria) in place of the third phase | 32.30 |
| `0494_annealed_alt_Pmmn_TiPt3` | quoted in the Supplement text, not plotted | annealed scan: Pmmn TiPt3 in place of the third phase | 19.40 |
| `0494_annealed_alt_Pt3Si_Pt2Si` | quoted in the Supplement text, not plotted | annealed scan: Pt3Si and Pt2Si in place of the third phase | 39.01 |
| `0494_annealed_alt_TiPt2` | quoted in the Supplement text, not plotted | annealed scan: TiPt2-type phase in place of the third phase | 26.22 |
| `0494_annealed_alt_TiPt8` | quoted in the Supplement text, not plotted | annealed scan: TiPt8 in place of the third phase | 19.41 |
| `0494_annealed_alt_all` | quoted in the Supplement text, not plotted | annealed scan: five of the alternative phases together in place of the third phase | 33.95 |
| `0494_annealed_alt_second_fcc` | quoted in the Supplement text, not plotted | annealed scan: a second Ti-Pt fcc phase in place of the third phase | 19.15 |
| `0494_annealed_mixed_TiSi` | quoted in the Supplement text, not plotted | annealed scan: third phase with only Ti and Si mixed on their sites | 12.47 |
| `0494_annealed_start0.980` | quoted in the Supplement text, not plotted | annealed scan: main fit with the third phase started from 0.980 x the computed cell | 19.28 |
| `0494_annealed_start0.985` | quoted in the Supplement text, not plotted | annealed scan: main fit with the third phase started from 0.985 x the computed cell | 13.29 |
| `0494_annealed_start0.995` | quoted in the Supplement text, not plotted | annealed scan: main fit with the third phase started from 0.995 x the computed cell | 14.06 |
| `0494_annealed_start1.000` | quoted in the Supplement text, not plotted | annealed scan: main fit with the third phase started from 1.000 x the computed cell | 18.74 |
| `0494_pred_for_TiSiPt5_hs` | quoted in the Supplement text, not plotted | predicted Ti2Pt8Si in place of the TiPt5Si-type phase | 14.50 |

## Database entries

Chemical system Pt-Si-Ti. The entries are kept per system and shared with the other targets in it:

- hull energies: `../../databases/snapshot/<database>/Pt-Si-Ti.json` (oqmd_v1.7, mp, alexandria_pbe_2025.07.02, alexandria_pbesol_optimade), with the binary and elemental subsystems in the same folders
- predicted structure (the OQMD entry the target was chosen from): `../../databases/snapshot/structures/oqmd/Ti2SiPt8_2149228.cif`
- search-match structures: `../../databases/searchmatch/<source>/Pt-Si-Ti/` (oqmd_ternary_phases, mp_ternary_phases, alexandria_pbe_ternary_phases, cod)
