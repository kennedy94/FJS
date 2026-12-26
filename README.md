# Flexible Job Shop Scheduling Problem with Nonlinear Routes and Position-Based Learning (FJS)

[![ANOR 2026](https://img.shields.io/badge/Annals%20of%20OR%202026-10.1007%2Fs10479--026--07414--4-0F766E)](https://doi.org/10.1007/s10479-026-07414-4)
[![JoS 2026](https://img.shields.io/badge/Journal%20of%20Scheduling%202026-10.1007%2Fs10951--025--00869--6-1D4ED8)](https://doi.org/10.1007/s10951-025-00869-6)
[![PhD Thesis USP](https://img.shields.io/badge/PhD%20Thesis%20IME--USP-2024-334155)](https://doi.org/10.11606/T.45.2024.tde-25042024-151416)
[![License: MIT](https://img.shields.io/badge/License-MIT-16A34A.svg)](LICENSE)

Official code, benchmark instances, and experimental results accompanying the PhD thesis and two Springer journal articles on the **Flexible Job Shop Scheduling Problem with Nonlinear Routes (Sequencing Flexibility) and Position-Based Learning Effect** (*makespan* minimization).

> **Interactive Web App & Technical Note (Free Personal Project):**
> This repository preserves the original C++ / IBM CPLEX 22.1 research artifact (`v1.0`) cited in the published papers. To explore the problem directly in your browser without CPLEX — with an interactive Gantt chart, Google OR-Tools CP-SAT in WebAssembly, trajectory metaheuristics, and thesis benchmarks — try the free web application at **[miniferramentas.com.br/fjs/](https://miniferramentas.com.br/fjs/)** (accompanied by the public mathematical technical note at **[miniferramentas.com.br/fjs/modelo/](https://miniferramentas.com.br/fjs/modelo/)**).

---

## Publications & Citation

If you use the benchmark instances, mathematical models, algorithms, or experimental results from this repository, please cite:

1. **Models, Constructive Heuristics & Benchmark Instances (Open Access)**
   K. A. G. Araujo, E. G. Birgin, and D. P. Ronconi (2026). *Models, constructive heuristics, and benchmark instances for the flexible job shop scheduling problem with nonlinear routes and position-based learning*. **Annals of Operations Research**, Vol. 365, Issue 2–3, pp. 319–387.
   - DOI: [10.1007/s10479-026-07414-4](https://doi.org/10.1007/s10479-026-07414-4) · [Free Access (SharedIt)](https://rdcu.be/T6Dqh7sVAXea) · [arXiv:2403.16766](https://arxiv.org/abs/2403.16766)

2. **Local Search, Neighborhood Reductions & Trajectory Metaheuristics**
   K. A. G. Araujo, E. G. Birgin, and D. P. Ronconi (2026). *Local search and trajectory metaheuristics for the flexible job shop scheduling problem with nonlinear routes and position-based learning*. **Journal of Scheduling**, Vol. 29, Issue 5, pp. 409–457.
   - DOI: [10.1007/s10951-025-00869-6](https://doi.org/10.1007/s10951-025-00869-6) · [Free Access (SharedIt)](https://rdcu.be/e2Zsf) · [arXiv:2403.16787](https://arxiv.org/abs/2403.16787)

3. **PhD Thesis (IME-USP, 2024)**
   K. A. G. de Araújo (2024). *The Flexible Job Shop Scheduling Problem with Sequence Flexibility and Position-Based Learning Effect*. PhD Thesis, Institute of Mathematics and Statistics, University of São Paulo (Advisor: Prof. Ernesto J. G. Birgin).
   - DOI: [10.11606/T.45.2024.tde-25042024-151416](https://doi.org/10.11606/T.45.2024.tde-25042024-151416) · [USP Digital Library](https://www.teses.usp.br/teses/disponiveis/45/45134/tde-25042024-151416/)

### BibTeX

```bibtex
@article{AraujoBirginRonconi2026ANOR,
  author  = {Araujo, Kennedy A. G. and Birgin, Ernesto G. and Ronconi, D{\'e}bora P.},
  title   = {Models, constructive heuristics, and benchmark instances for the flexible job shop scheduling problem with nonlinear routes and position-based learning},
  journal = {Annals of Operations Research},
  year    = {2026},
  volume  = {365},
  number  = {2--3},
  pages   = {319--387},
  doi     = {10.1007/s10479-026-07414-4}
}

@article{AraujoBirginRonconi2026JoS,
  author  = {Araujo, K. A. G. and Birgin, E. G. and Ronconi, D. P.},
  title   = {Local search and trajectory metaheuristics for the flexible job shop scheduling problem with nonlinear routes and position-based learning},
  journal = {Journal of Scheduling},
  year    = {2026},
  volume  = {29},
  number  = {5},
  pages   = {409--457},
  doi     = {10.1007/s10951-025-00869-6}
}

@phdthesis{Araujo2024Thesis,
  author  = {Ara{\'u}jo, Kennedy Anderson Guimar{\~a}es de},
  title   = {The Flexible Job Shop Scheduling Problem with Sequence Flexibility and Position-Based Learning Effect},
  school  = {Institute of Mathematics and Statistics, University of S{\~a}o Paulo (IME-USP)},
  year    = {2024},
  doi     = {10.11606/T.45.2024.tde-25042024-151416}
}
```

*(GitHub also supports one-click citation via [`CITATION.cff`](CITATION.cff).)*

---

## Problem Summary

Each instance specifies:
- A set of operations $O$, a set of machines $F$, eligible machines $F_i \subseteq F$ for each operation $i \in O$, and standard processing times $p_{ik}$ for $k \in F_i$.
- Precedence constraints given by an arbitrary **Directed Acyclic Graph (DAG)** $D = (O, A_b)$ (**nonlinear routes**, generalizing linear chains to support parallel branches and assemblies such as in the online printing industry).
- A **position-based learning effect**: when operation $i$ is processed at the $r$-th position ($r = 1, 2, \dots$) on machine $k$, its actual integer processing time is:

$$\psi_\alpha(p_{ik}, r) = \left\lfloor 100 \cdot p_{ik} \cdot r^{-\alpha} + \frac{1}{2} \right\rfloor$$

where $\alpha > 0$ is the learning index evaluated at $\alpha \in \{0.1, 0.2, 0.3\}$ (representing an average makespan reduction of 6.55%, 12.65%, and 18.21% on the small-scale testbed).

> **CLI Sign Convention:** In the papers $\alpha > 0$ appears as $r^{-\alpha}$; in the C++ CLI executable (`-a`), pass the **negative** exponent directly (e.g. `-a -0.1`, `-a -0.2`, `-a -0.3`), since `Cenario::learningFunction` computes `round(p * pow(pos, alpha))` after scaling $p_{ik}$ by `100`.

---

## Repository Structure

All C++ source files (`code/`), experimental outputs (`results/`), and benchmark suites (`instances/`) are preserved intact for reproducibility. The untouched pre-documentation commit is archived under tag `v1.0-paper-raw`.

```text
FJS/
├── code/                        # Original C++14 implementation (preserved intact)
│   ├── main.cpp                 # CLI entry point (MILP, CP, EST/ECT, LS, ILS, TS, SA, GRASP, TAYEBI)
│   ├── Modelos.{h,cpp}          # Position-based MILP (CPLEX) and CP (CP Optimizer) models
│   ├── Cenario.{h,cpp}          # Instance parser, learning function, and problem data
│   ├── SolutionGraph.{h,cpp}    # Disjunctive graph representation, critical path, moves & perturbations
│   ├── Heuristics.{h,cpp}       # Constructive heuristics (EST/SPT, ECT), RN/CN Local Search, ILS, TS, SA, GRASP
│   ├── Tayebi.{h,cpp}           # Reimplementation of GVNSWAF (Tayebi Araghi et al., 2014)
│   ├── FJS.{h,cpp}              # Data container used by TayebiGA
│   └── Arc.{h,cpp}, Operation.h, SolutionNode.{h,cpp}, GraphAlgorithms.{h,cpp}
├── instances/
│   ├── small-sized/             # 60 small-scale DAG instances (miniDAFJS01..30.txt, miniYFJS01..30.txt) + MAPPING.md
│   ├── large-sized/             # 50 large-scale DAG instances (DAFJS01..30.txt, YFJS01..20.txt)
│   ├── classical/               # Classical FJS linear-route benchmarks:
│   │   ├── brandimarte & Fattahi/ # 35 instances (MK01..15, mfjs01..10, sfjs01..10 — DAG format)
│   │   ├── barnes/              # 21 instances (classical linear format)
│   │   ├── dauzere/             # 18 instances (classical linear format)
│   │   └── hurink/              # edata (66), rdata (66), vdata (66) (classical linear format)
│   └── instance-generator/      # C/C++ generators (dagenerator.c, ygenerator.cpp) from Birgin et al. (2014)
├── results/                     # Complete experimental CSV/XLSX outputs & aggregation scripts
│   ├── small-sized/             # Detailed metaheuristic & heuristic runs (small-scale)
│   ├── large-sized/             # Detailed metaheuristic & heuristic runs (large-scale)
│   ├── classical/               # Detailed runs on classical FJS benchmarks
│   ├── summary-*.csv            # Per-method aggregated summaries
│   ├── results.csv, results.xlsx, main.py, Projetos.zip
├── graphs-generator/            # Python helper scripts (imprimir_gantt.py, run.py)
├── irace_files.zip              # Full irace parameter calibration logs & configurations
├── makefile                     # Original Linux Makefile (IBM CPLEX 22.1)
├── run-template.sh              # Batch execution template used in the experiments
├── FJS.sln / FJS.vcxproj*       # Visual Studio project files
├── CITATION.cff                 # Structured citation metadata
└── LICENSE                      # MIT License
```

> **Note on `instances/small-sized/` naming:** Starting in `v1.0`, the 60 files in `instances/small-sized/` match **1-to-1** with Table B1 of the published *Annals of Operations Research* (2026) article (`miniDAFJS01.txt`–`miniDAFJS30.txt` and `miniYFJS01.txt`–`miniYFJS30.txt`). See [`instances/small-sized/MAPPING.md`](instances/small-sized/MAPPING.md) for the exact correspondence to the original generator names (`DA_2_5_*`, `DAFJS_3_5_*`, `YFJS_*`) stored in `results/*.csv`.

---

## Instance Formats

### 1. Nonlinear-Route (DAG) Format (`small-sized/`, `large-sized/`, `brandimarte & Fattahi/`)

```plaintext
0 0        # auxiliary header values (ignored by parser)
5 3 2      # |O| = 5 operations, |A_b| = 3 precedence arcs, |F| = 2 machines

0 1        # precedence arc (0 -> 1)
0 2        # precedence arc (0 -> 2)
3 4        # precedence arc (3 -> 4)

2 0 1 1 2  # op 0: 2 eligible machines -> (machine 0, p=1), (machine 1, p=2)
1 1 2      # op 1: 1 eligible machine  -> (machine 1, p=2)
2 0 1 1 2  # op 2: 2 eligible machines -> (machine 0, p=1), (machine 1, p=2)
1 0 1      # op 3: 1 eligible machine  -> (machine 0, p=1)
2 0 1 1 2  # op 4: 2 eligible machines -> (machine 0, p=1), (machine 1, p=2)
```

Precedence arcs visualization:

![graph](https://github.com/user-attachments/assets/e97ff7c0-2016-4de1-bea9-175c26381aa8)

### 2. Classical Linear-Route Format (`barnes/`, `dauzere/`, `hurink/`)

First line: `nJobs nMachines`, followed by one line per job specifying `nOpsInJob` and, for each operation, `nEligibleMachines` followed by pairs `(machineId processingTime)`.

> **Important Reproducibility Note (`areClassicInstances` flag):**
> Because `code/Cenario.cpp` (line 24) and `code/FJS.cpp` (line 55) are preserved verbatim from the final classical benchmark batch, they currently have `bool areClassicInstances = true;`.
> - Set `areClassicInstances = false;` when running **DAG instances** (`instances/small-sized/`, `instances/large-sized/`, and `instances/classical/brandimarte & Fattahi/`).
> - Keep `areClassicInstances = true;` when running **classical linear-route instances** (`barnes/`, `dauzere/`, `hurink/`).

---

## Prerequisites & Build Instructions

### Prerequisites
- **IBM ILOG CPLEX Optimization Studio 22.1+** (CPLEX + CP Optimizer + Concert Technology)
- **g++** with C++14 support (experiments were compiled with `g++ 10.2.1` on Linux x86-64)

### Compiling on Linux

The original `makefile` contains local paths (`/home/kennedy/CPLEX_Studio221`) and inline comments after line continuations. To compile directly from the `code/` directory without editing `code/`, run:

```bash
export IBMDIR=/opt/ibm/ILOG/CPLEX_Studio221  # adjust to your CPLEX installation path

cd code
g++ -O3 -DNDEBUG -std=c++14 -fPIC -fexceptions -frounding-math -m64 \
  -I"$IBMDIR/cpoptimizer/include" \
  -I"$IBMDIR/cplex/include" \
  -I"$IBMDIR/concert/include" \
  Arc.cpp GraphAlgorithms.cpp Heuristics.cpp Cenario.cpp Modelos.cpp \
  SolutionGraph.cpp SolutionNode.cpp Tayebi.cpp FJS.cpp main.cpp \
  -L"$IBMDIR/cpoptimizer/lib/x86-64_linux/static_pic" -lcp \
  -L"$IBMDIR/cplex/lib/x86-64_linux/static_pic" -lcplex -lilocplex \
  -L"$IBMDIR/concert/lib/x86-64_linux/static_pic" -lconcert \
  -lpthread -lm -ldl \
  -o ../FJS
```

---

## CLI Usage & Calibrated Parameters

General syntax:

```bash
./FJS -i <instance_path> -o <output_csv> -t <time_limit_s> -a <-alpha> -s <seed> [method options]
```

*(Pass `-s 0` to seed from the system clock, or any positive integer for deterministic runs.)*

### Exact Models (ANOR 2026)

```bash
# Position-based CP model (IBM CP Optimizer, with warm start)
./FJS -i instances/small-sized/miniDAFJS01.txt -o cp-output.csv -t 3600 -a -0.3 -s 91287 -m MODELOCP

# Position-based MILP model (IBM CPLEX)
./FJS -i instances/small-sized/miniDAFJS01.txt -o milp-output.csv -t 3600 -a -0.3 -s 91287 -m MODELOMILP
```

### Constructive Heuristics & Local Search (ANOR 2026 & JoS 2026)

> Note: In the C++ CLI, the **EST** constructive heuristic (Earliest Starting Time, Algorithm 1 in ANOR 2026) is invoked via `-he SPT`.

```bash
# Constructive heuristics: ECT, SPT (= EST in papers), or Best
./FJS -i instances/large-sized/DAFJS01.txt -o ect-output.csv -t 60 -a -0.3 -s 91287 -ls None -lse None -he ECT -mh None

# Local Search (Neighborhood: Full | Reduced | CriticalReduced; Strategy: Best | First)
./FJS -i instances/large-sized/DAFJS01.txt -o ls-rn-output.csv -t 60 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh None -tol 0 -c 0
```

### Trajectory Metaheuristics — Calibrated `irace` Parameters (JoS 2026)

Common flags: `-tol 0` (run local search to completion), `-c 0` (**RN** — Reduced Neighborhood) or `-c 1` (**CN** — Cropped Neighborhood).

```bash
# Tabu Search — Reduced Neighborhood (TS-RN, top overall at 5 min in JoS 2026)
./FJS -i instances/large-sized/DAFJS01.txt -o ts-rn.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh TS -tol 0 -c 0 -itmax 0 -tsize 9

# Tabu Search — Cropped Neighborhood (TS-CN)
./FJS -i instances/large-sized/DAFJS01.txt -o ts-cn.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh TS -tol 0 -c 1 -itmax 0 -tsize 5

# Iterated Local Search — Cropped Neighborhood (ILS-CN, fastest incumbent drop for short budgets)
./FJS -i instances/large-sized/DAFJS01.txt -o ils-cn.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh ILS -tol 0 -c 1 -itmax 1 -ellmin 1 -ellmax 3

# Iterated Local Search — Reduced Neighborhood (ILS-RN)
./FJS -i instances/large-sized/DAFJS01.txt -o ils-rn.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh ILS -tol 0 -c 0 -itmax 1 -ellmin 2 -ellmax 4

# Simulated Annealing (SA)
./FJS -i instances/large-sized/DAFJS01.txt -o sa.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh SA -tol 0 -c 0 -itmax -1 --pertMin 3 --pertMax 3 --T0m 0.78 --T0p 0.79 --Tf 0.001 --deltaMin 0.82 --deltaMax 0.82 -fType fix

# GRASP — Cropped Neighborhood (GRASP-CN) / Reduced Neighborhood (GRASP-RN, -c 0 -alphaGRASP 0.38)
./FJS -i instances/large-sized/DAFJS01.txt -o grasp-cn.csv -t 300 -a -0.3 -s 91287 -ls Reduced -lse Best -he Best -mh GRASP -tol 0 -c 1 -itmax 1 -alphaGRASP 0.59

# GVNSWAF Genetic Algorithm (Tayebi Araghi et al., 2014 — uppercase TAYEBI required)
./FJS -i instances/classical/barnes/mt10c1.txt -o tayebi.csv -t 300 -a -0.3 -s 91287 -m TAYEBI
```

---

## Contact

- **Author:** Kennedy A. G. de Araújo, PhD ([ORCID](https://orcid.org/0000-0003-2917-025X) · [Google Scholar](https://scholar.google.com.br/citations?user=MM-0k6QAAAAJ&hl=pt-BR) · [LinkedIn](https://www.linkedin.com/in/araujokennedy/))
- **E-mail:** [contato@miniferramentas.com.br](mailto:contato@miniferramentas.com.br)
- **Interactive Web App & Technical Notes:** [miniferramentas.com.br/fjs/](https://miniferramentas.com.br/fjs/)
