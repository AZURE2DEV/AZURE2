# An extract of an ENDF/B-VIII.1 evaluation (test data of `pyazr.endf`)

`h-002_He_004_extract.endf`: records of the ENDF/B-VIII.1 evaluation of 3He + 4He (incident-helion sublibrary,
MAT 228; I.J. Thompson (LLNL) and the INDEN light-element collaboration, EVAL-OCT22), kept for the tests of
`pyazr.endf` with the PI's agreement (2026-11-14).

- **Source**: NNDC, ENDF/B-VIII.1 release, helion sublibrary archive (`helium3s`, MD5
  `402f3675ca8fb2b4dc02624a1de7ca3a` as published); the file `h-002_He_004.endf` of that archive (257 564 bytes, MD5
  `badff4280df4053830547ee2e6d0d581`).
- **Records kept, unchanged, in their order** (182 lines, 13 680 bytes, MD5 `210938d3e02baa26f114bc19a1ab83e9`):
  the tape's first line (TPID); MF=1/MT=451 whole (header, text and directory, 51 lines) with its SEND and FEND;
  MF=2/MT=151 whole (84 lines) with its SEND and FEND; MF=3/MT=600 (36 lines) with its SEND and the FEND of MF=3;
  MEND and TEND.  **Left out**: MF=3/MT=2, MF=6/MT=2 and MF=6/MT=600 (and the SEND of MF=3/MT=2, the FEND of MF=6).
  The directory of MF=1 still lists the sections left out: the format check reports exactly that, and the tests
  expect it.
- **Citation** asked by the archive's LICENSE: D.A. Brown, M.B. Chadwick, R. Capote, et al., "ENDF/B-VIII.0: The 8th
  Major Release of the Nuclear Reaction Data Library with CIELO-project Cross Sections, New Standards and Thermal
  Scattering Data", Nuclear Data Sheets 148, 1-142 (2018).

`p-C012_hand.endf` is not from a library: a hand-written p + 12C file (MF=1, MF=3/MT=2, MF=6/MT=2 LAW=5 LTP=2 with
made-up coefficients) that `pyazr/examples/endf_evaluation.py` reads; written with `tests/pyazr/endf_testfiles.py`.

## MF=2 sections of six ENDF/B-VIII.1 neutron evaluations, with FUDGE reference cross sections

Test data of `tests/pyazr/endf_reich_moore_test.py` (Reich-Moore-form files, LRF=3 and LRF=7 with KRM=3).

- **Source**: NNDC, ENDF/B-VIII.1 release (distributed 2024-08-30), neutron sublibrary; per file the MF=2/MT=151
  section, unchanged, with its SEND line (the test wraps it in a material with `tests/pyazr/endf_testfiles.py`):

  | file | evaluation (MF=1 header) | source file (bytes, MD5) | section (MD5) |
  |---|---|---|---|
  | `n-014_Si_029_mf2.endf` | MAT 1428, INDEN/ORNL EVAL-DEC18, Pigni, Arbanas, Capote, Trkov et al.; LRF=7 KRM=3 IFG=0, two spin groups without levels | `n-014_Si_029.endf` (1 884 192, `7453aa56cde2d2dbd629f15bad9b42cc`) | `1336017666d613f1e393c3bad35036d3` |
  | `n-014_Si_030_mf2.endf` | MAT 1431, INDEN/ORNL EVAL-DEC18, Pigni, Arbanas, Capote, Trkov et al.; LRF=7 KRM=3 IFG=0 | `n-014_Si_030.endf` (1 559 216, `d71b9833efb0729421950869353232b0`) | `7c6fbd70903eedcc61137e3e69aa3a0f` |
  | `n-033_As_073_mf2.endf` | MAT 3319, LANL EVAL-MAR10, T. Kawano; LRF=3 NAPS=1 | `n-033_As_073.endf` (2 226 344, `d9be30ed87ef02b1eae98c870fbd7f0b`) | `791b5afb4f85940ea0b29570aad485f7` |
  | `n-036_Kr_086_mf2.endf` | MAT 3649, BNL EVAL-SEP21, M. Vorabbi, G.P.A. Nobre, D. Brown; LRF=3 NAPS=0 | `n-036_Kr_086.endf` (3 613 572, `4afcec677bcd147ad387081ebc9c6aad`) | `dc9fecae96ef18493937388b09ea46fd` |
  | `n-038_Sr_088_mf2.endf` | MAT 3837, ORNL EVAL-AUG23, M. Pigni, J. McDonnell, K. Guber; LRF=7 KRM=3, a background R-matrix (KBK=1, LBK=2) in each of its seven spin groups | `n-038_Sr_088.endf` (481 916, `196c4af663c179c2784a1a56aa1e2274`) | `364e58d7e3d5dd4d8b33dd79af0e5390` |
  | `n-094_Pu_241_mf2.endf` | MAT 9443, ORNL/CEA EVAL-JUL23, Weston, Wright, Derrien + CEA: Noguere; LRF=3 with fission widths GFA, GFB | `n-094_Pu_241.endf` (364 496, `b23b6bdd10619a52c49a756b128dc0cc`) | `c4d63ce6393249bfd3f02745ed82d5fd` |

- **References** `n-*_fudge.csv` (energy in eV, lab; total, elastic, capture and, for 241Pu, fission cross sections in
  b; 88Sr's all-zero fission column left out): FUDGE 6.13.0's
  reconstruction at 0 K of the resolved range of the same ENDF/B-VIII.1 file (`reconstructResonances`, no MF=3
  background, no Doppler broadening), on its grid of 400 logarithmic points plus points on and around every
  resonance; kept here are 40 of its points at E >= 1 eV, evenly spaced in the grid index, digits unchanged.
- **Citation**: as above (ENDF/B-VIII.0, Nuclear Data Sheets 148, 1-142 (2018)) and the evaluation of each file.

## MF=2 sections of two ENDF/B-VIII.1 Breit-Wigner neutron evaluations, with FUDGE reference cross sections

Test data of `tests/pyazr/endf_breit_wigner_test.py` (LRF=2, multilevel Breit-Wigner).

- **Source**: NNDC, ENDF/B-VIII.1 release (distributed 2024-08-30), neutron sublibrary; per file the MF=2/MT=151
  section, unchanged, with its SEND line:

  | file | evaluation (MF=1 header) | source file (bytes, MD5) | section (MD5) |
  |---|---|---|---|
  | `n-010_Ne_020_mf2.endf` | MAT 1025, NRG EVAL-DEC15, A.J. Koning and D. Rochman (TENDL-2015); LRF=2 NAPS=1, 13 levels in l = 0-2, one below 0 | `n-010_Ne_020.endf` (2 632 260, `2f846c0e5537752abd47b7ee39f66149`) | `cae0c9b89f863e15809f1c2673bbb881` |
  | `n-092_U_232_mf2.endf` | MAT 9219, JAEA EVAL-JAN10, O. Iwamoto, T. Nakagawa et al.; LRF=2 NAPS=0, 43 s-wave levels with fission widths | `n-092_U_232.endf` (2 645 256, `79992ee2db3c8e61e1a2af846f234f60`) | `fe60964c5b112500ea9c2ccedd649db1` |

- **References** `n-010_Ne_020_fudge.csv` (total, elastic, capture) and `n-092_U_232_fudge.csv` (and fission): FUDGE
  6.13.0's reconstruction at 0 K of the resolved range of the same file (`reconstructResonances`, MLBW, no MF=3
  background, no Doppler broadening) on the grid described above (400 logarithmic points plus points on and around
  every resonance), as written by the ENDF agentic-fit survey (`check/reference_fudge.csv` of its entries 20Ne+n, MD5
  `af60d8bd5fc4d9de22ee02cd9497f437`, and 232U+n, MD5 `1642241fbc0d7de485c84561fee7699a`); kept here are 40 of its
  points at E >= 1 eV, evenly spaced in the grid index, digits unchanged, the all-zero fission column of 20Ne left out.
- **Citation**: as above (ENDF/B-VIII.0, Nuclear Data Sheets 148, 1-142 (2018)) and the evaluation of each file.
