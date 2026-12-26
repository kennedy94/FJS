# Small-Scale Benchmark Instances (`miniDAFJS` & `miniYFJS`) — Filename Mapping

Starting in tag **`v1.0`**, all 60 files in `instances/small-sized/` match **1-to-1** with **Table B1, Table B3, and Tables B5–B13** of:

> K. A. G. Araujo, E. G. Birgin, and D. P. Ronconi (2026). *Models, constructive heuristics, and benchmark instances for the flexible job shop scheduling problem with nonlinear routes and position-based learning*. **Annals of Operations Research**, 365(2–3), 319–387. DOI: `10.1007/s10479-026-07414-4`.

Because the raw CSV outputs in `results/` preserve the original generator filenames (`DA_2_5_*`, `DAFJS_3_5_*`, `YFJS_*`) and the pre-`v1.0` snapshot (`v1.0-paper-raw`) had a 10-index cyclic shift on `miniDAFJS*`, the complete verified correspondence is documented below.

## DA-Type Small-Scale Instances (`miniDAFJS01.txt` – `miniDAFJS30.txt`)

| Published Name (`v1.0` & ANOR/JoS 2026 Tables) | Original Name in `results/*.csv` | Legacy Filename (`v1.0-paper-raw`) | $\|F\|$ | $\|O\|$ | $n$ (jobs) | $\|A_b\|$ | $\sum_{i \in O} \|F_i\|$ |
|---|---|---|---:|---:|---:|---:|---:|
| `miniDAFJS01.txt` | `DA_2_5_1` | `miniDAFJS11` | 5 | 14 | 2 | 14 | 44 |
| `miniDAFJS02.txt` | `DA_2_5_10` | `miniDAFJS12` | 5 | 11 | 2 | 9 | 35 |
| `miniDAFJS03.txt` | `DA_2_5_11` | `miniDAFJS13` | 5 | 10 | 2 | 12 | 31 |
| `miniDAFJS04.txt` | `DA_2_5_12` | `miniDAFJS14` | 5 | 9 | 2 | 9 | 29 |
| `miniDAFJS05.txt` | `DA_2_5_13` | `miniDAFJS15` | 5 | 15 | 2 | 15 | 38 |
| `miniDAFJS06.txt` | `DA_2_5_14` | `miniDAFJS16` | 5 | 14 | 2 | 14 | 46 |
| `miniDAFJS07.txt` | `DA_2_5_15` | `miniDAFJS17` | 5 | 11 | 2 | 10 | 34 |
| `miniDAFJS08.txt` | `DA_2_5_16` | `miniDAFJS18` | 5 | 9 | 2 | 8 | 24 |
| `miniDAFJS09.txt` | `DA_2_5_17` | `miniDAFJS19` | 5 | 15 | 2 | 13 | 47 |
| `miniDAFJS10.txt` | `DA_2_5_18` | `miniDAFJS20` | 5 | 11 | 2 | 10 | 32 |
| `miniDAFJS11.txt` | `DA_2_5_19` | `miniDAFJS21` | 5 | 18 | 2 | 16 | 43 |
| `miniDAFJS12.txt` | `DA_2_5_2` | `miniDAFJS22` | 5 | 12 | 2 | 12 | 38 |
| `miniDAFJS13.txt` | `DA_2_5_20` | `miniDAFJS23` | 5 | 10 | 2 | 8 | 27 |
| `miniDAFJS14.txt` | `DA_2_5_3` | `miniDAFJS24` | 5 | 14 | 2 | 12 | 44 |
| `miniDAFJS15.txt` | `DA_2_5_4` | `miniDAFJS25` | 5 | 11 | 2 | 11 | 35 |
| `miniDAFJS16.txt` | `DA_2_5_5` | `miniDAFJS26` | 5 | 13 | 2 | 12 | 42 |
| `miniDAFJS17.txt` | `DA_2_5_6` | `miniDAFJS27` | 5 | 11 | 2 | 11 | 30 |
| `miniDAFJS18.txt` | `DA_2_5_7` | `miniDAFJS28` | 5 | 11 | 2 | 10 | 34 |
| `miniDAFJS19.txt` | `DA_2_5_8` | `miniDAFJS29` | 5 | 12 | 2 | 10 | 36 |
| `miniDAFJS20.txt` | `DA_2_5_9` | `miniDAFJS30` | 5 | 13 | 2 | 11 | 40 |
| `miniDAFJS21.txt` | `DAFJS_3_5_1` | `miniDAFJS01` | 5 | 19 | 3 | 20 | 60 |
| `miniDAFJS22.txt` | `DAFJS_3_5_10` | `miniDAFJS02` | 5 | 18 | 3 | 18 | 57 |
| `miniDAFJS23.txt` | `DAFJS_3_5_2` | `miniDAFJS03` | 5 | 21 | 3 | 18 | 66 |
| `miniDAFJS24.txt` | `DAFJS_3_5_3` | `miniDAFJS04` | 5 | 18 | 3 | 17 | 56 |
| `miniDAFJS25.txt` | `DAFJS_3_5_4` | `miniDAFJS05` | 5 | 17 | 3 | 17 | 51 |
| `miniDAFJS26.txt` | `DAFJS_3_5_5` | `miniDAFJS06` | 5 | 17 | 3 | 15 | 53 |
| `miniDAFJS27.txt` | `DAFJS_3_5_6` | `miniDAFJS07` | 5 | 19 | 3 | 16 | 57 |
| `miniDAFJS28.txt` | `DAFJS_3_5_7` | `miniDAFJS08` | 5 | 16 | 3 | 15 | 48 |
| `miniDAFJS29.txt` | `DAFJS_3_5_8` | `miniDAFJS09` | 5 | 14 | 3 | 15 | 47 |
| `miniDAFJS30.txt` | `DAFJS_3_5_9` | `miniDAFJS10` | 5 | 22 | 3 | 21 | 61 |

## Y-Type Small-Scale Instances (`miniYFJS01.txt` – `miniYFJS30.txt`)

| Published Name (`v1.0` & ANOR/JoS 2026 Tables) | Original Name in `results/*.csv` | Legacy Filename (`v1.0-paper-raw`) | $\|F\|$ | $\|O\|$ | $n$ (jobs) | $\|A_b\|$ | $\sum_{i \in O} \|F_i\|$ |
|---|---|---|---:|---:|---:|---:|---:|
| `miniYFJS01.txt` | `YFJS_4_4_7_5_0` | `miniYFJS01` | 7 | 16 | 4 | 12 | 54 |
| `miniYFJS02.txt` | `YFJS_4_4_7_5_1` | `miniYFJS02` | 7 | 16 | 4 | 12 | 44 |
| `miniYFJS03.txt` | `YFJS_4_4_7_5_2` | `miniYFJS03` | 7 | 16 | 4 | 12 | 45 |
| `miniYFJS04.txt` | `YFJS_4_4_7_5_3` | `miniYFJS04` | 7 | 16 | 4 | 12 | 53 |
| `miniYFJS05.txt` | `YFJS_4_4_7_5_4` | `miniYFJS05` | 7 | 16 | 4 | 12 | 55 |
| `miniYFJS06.txt` | `YFJS_4_4_7_5_5` | `miniYFJS06` | 7 | 16 | 4 | 12 | 51 |
| `miniYFJS07.txt` | `YFJS_4_4_7_5_6` | `miniYFJS07` | 7 | 16 | 4 | 12 | 48 |
| `miniYFJS08.txt` | `YFJS_4_4_7_5_7` | `miniYFJS08` | 7 | 16 | 4 | 12 | 49 |
| `miniYFJS09.txt` | `YFJS_4_4_7_5_8` | `miniYFJS09` | 7 | 16 | 4 | 12 | 51 |
| `miniYFJS10.txt` | `YFJS_4_4_7_5_9` | `miniYFJS10` | 7 | 16 | 4 | 12 | 59 |
| `miniYFJS11.txt` | `YFJS_5_4_7_5_0` | `miniYFJS11` | 7 | 20 | 5 | 15 | 56 |
| `miniYFJS12.txt` | `YFJS_5_4_7_5_1` | `miniYFJS12` | 7 | 20 | 5 | 15 | 68 |
| `miniYFJS13.txt` | `YFJS_5_4_7_5_2` | `miniYFJS13` | 7 | 20 | 5 | 15 | 69 |
| `miniYFJS14.txt` | `YFJS_5_4_7_5_3` | `miniYFJS14` | 7 | 20 | 5 | 15 | 59 |
| `miniYFJS15.txt` | `YFJS_5_4_7_5_4` | `miniYFJS15` | 7 | 20 | 5 | 15 | 53 |
| `miniYFJS16.txt` | `YFJS_5_4_7_5_5` | `miniYFJS16` | 7 | 20 | 5 | 15 | 63 |
| `miniYFJS17.txt` | `YFJS_5_4_7_5_6` | `miniYFJS17` | 7 | 20 | 5 | 15 | 57 |
| `miniYFJS18.txt` | `YFJS_5_4_7_5_7` | `miniYFJS18` | 7 | 20 | 5 | 15 | 51 |
| `miniYFJS19.txt` | `YFJS_5_4_7_5_8` | `miniYFJS19` | 7 | 20 | 5 | 15 | 58 |
| `miniYFJS20.txt` | `YFJS_5_4_7_5_9` | `miniYFJS20` | 7 | 20 | 5 | 15 | 62 |
| `miniYFJS21.txt` | `YFJS_6_4_7_5_0` | `miniYFJS21` | 7 | 24 | 6 | 18 | 72 |
| `miniYFJS22.txt` | `YFJS_6_4_7_5_1` | `miniYFJS22` | 7 | 24 | 6 | 18 | 82 |
| `miniYFJS23.txt` | `YFJS_6_4_7_5_2` | `miniYFJS23` | 7 | 24 | 6 | 18 | 78 |
| `miniYFJS24.txt` | `YFJS_6_4_7_5_3` | `miniYFJS24` | 7 | 24 | 6 | 18 | 62 |
| `miniYFJS25.txt` | `YFJS_6_4_7_5_4` | `miniYFJS25` | 7 | 24 | 6 | 18 | 76 |
| `miniYFJS26.txt` | `YFJS_6_4_7_5_5` | `miniYFJS26` | 7 | 24 | 6 | 18 | 67 |
| `miniYFJS27.txt` | `YFJS_6_4_7_5_6` | `miniYFJS27` | 7 | 24 | 6 | 18 | 81 |
| `miniYFJS28.txt` | `YFJS_6_4_7_5_7` | `miniYFJS28` | 7 | 24 | 6 | 18 | 67 |
| `miniYFJS29.txt` | `YFJS_6_4_7_5_8` | `miniYFJS29` | 7 | 24 | 6 | 18 | 80 |
| `miniYFJS30.txt` | `YFJS_6_4_7_5_9` | `miniYFJS30` | 7 | 24 | 6 | 18 | 72 |
