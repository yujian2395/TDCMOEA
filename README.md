# TDCMOEA

## Introduction

This repository provides the MATLAB implementation of 
**Three-Stage Co-Evolutionary Framework Based on Neighborhood 
Density for Constrained Multi-objective Optimization Problems 
(TDCMOEA)**.

TDCMOEA is designed to address constrained multi-objective 
optimization problems (CMOPs) by balancing convergence, 
diversity, and feasibility throughout the evolutionary process.

The proposed algorithm integrates a three-stage co-evolutionary 
framework, a layered progressive constraint-handling strategy, 
a neighborhood density-enhanced hybrid dominance relation, 
and a two-factor adaptive diversity enhancement mechanism.

## Main Features

- **Three-stage co-evolutionary framework:** Coordinates four 
  complementary archives to perform forward exploration, 
  progressive constraint handling, and feasibility exploitation.

- **Progressive constraint handling:** Groups constraints using 
  Jaccard similarity and complete-linkage clustering, ranks 
  constraint groups according to their violation characteristics, 
  and progressively activates them during the evolutionary process.

- **Neighborhood density-enhanced hybrid dominance:** Incorporates 
  objective dominance, constraint violation, and local neighborhood 
  density to balance convergence and diversity.

- **Adaptive diversity enhancement:** Adjusts the relative 
  importance of constraint violation and angular diversity 
  according to evolutionary progress and the feasible-solution ratio.

## Algorithm Framework

| Stage | Active Archives | Main Purpose |
|-------|-----------------|--------------|
| Stage 1 | FA, FEA, DA | Forward exploration |
| Stage 2 | FEA, DA, LPCA | Layered progressive constraint handling |
| Stage 3 | FEA, DA | Feasibility exploitation and diversity maintenance |

The four complementary archives are:

- **FA:** Forward-exploration Archive.
- **FEA:** Feasibility-exploitation Archive.
- **DA:** Diversity Archive.
- **LPCA:** Layered Progressive Constraint Archive.

## Source Code

| File | Description |
|------|-------------|
| `TDCMOEA.m` | Main procedure of TDCMOEA, including stage transitions, archive coordination, and constraint activation. |
| `ConstraintGrouping.m` | Jaccard-based constraint grouping, complete-linkage clustering, and group priority ranking. |
| `DominationCal.m` | Neighborhood density-enhanced hybrid dominance and non-dominated solution identification. |
| `ForwardexplorationArchive.m` | Forward exploration toward the unconstrained Pareto front. |
| `FeasibilityexploitationArchive.m` | Feasibility-oriented environmental selection and convergence enhancement. |
| `DiversityArchive.m` | Reference vector-based selection with a two-factor adaptive weight mechanism. |
| `LayeredProgressiveConstraintArchive.m` | Progressive search and environmental selection under activated constraint groups. |

## Modified Benchmark Problems

Five variants of DAS-CMOP6 are provided to investigate 
algorithm performance under different constraint configurations.

| Problem Class | Modification |
|---------------|--------------|
| `DASCMOP61` | Constraint difficulty factors |
| `DASCMOP62` | Horizontal positions of elliptical constraints |
| `DASCMOP63` | Vertical positions of elliptical constraints |
| `DASCMOP64` | Shape parameters of elliptical constraints |
| `DASCMOP65` | Rotation angles of elliptical constraints |

These variants are based on DAS-CMOP6, with modifications 
to selected constraint parameters.

## Parameter Settings

The following parameters are used in the implementation.

| Parameter | Description | Value |
|-----------|-------------|-------|
| `e1` | Environmental selection strategy for FA | 1 |
| `e2` | Environmental selection strategy for FEA | 1 |
| `overlapThreshold` | Jaccard similarity threshold | 0.15 |
| `R` | Neighborhood activation radius | 1e-3 |
| `n1` | Neighbor-count difference threshold | 15 |
| `t1` | First stage transition threshold | 0.35 |
| `t2` | Second stage transition threshold | 0.70 |

The environmental selection parameters `e1` and `e2` 
support the following options:

1. SPEA2-based selection
2. NSGA-II-based selection
3. Modified NSGA-III-based selection

The neighborhood radius `R` is defined in the normalized 
objective space. Setting `R = 0` disables neighborhood-based 
pruning in `DominationCal.m`.

## Requirements

- MATLAB
- Statistics and Machine Learning Toolbox
- PlatEMO

PlatEMO is available at:

https://github.com/BIMK/PlatEMO

## Instructions for Use

1. Download and install PlatEMO.
2. Clone or download this repository.
3. Place the TDCMOEA source files in a dedicated algorithm 
   directory under PlatEMO.
4. Place the modified benchmark problem files in an 
   appropriate problem directory under PlatEMO, ensuring 
   that each MATLAB class name matches its filename.
5. Launch MATLAB and start PlatEMO.
6. Select TDCMOEA and the desired benchmark problem, 
   configure the experimental parameters, and run the algorithm.

The population size, maximum number of function evaluations, 
number of independent runs, and benchmark-specific settings 
should follow the experimental configuration reported in 
the accompanying manuscript.

## Regression Tests

The repository also provides regression tests for selected 
algorithm components.

| Test File | Purpose |
|-----------|---------|
| `test_DominationCal.m` | Tests neighborhood activation, objective-scale invariance, and empty-neighborhood handling. |
| `test_FeasibilityexploitationArchive.m` | Tests the preservation of feasible solutions during archive updates. |
| `test_LayeredProgressiveConstraintArchive.m` | Tests active-constraint independence, index alignment, and fallback selection. |

The tests can be executed individually in MATLAB:

```matlab
test_DominationCal
test_FeasibilityexploitationArchive
test_LayeredProgressiveConstraintArchive
```

## Reproducibility

The source code, modified benchmark problems, and regression 
tests are provided to facilitate verification and reproduction 
of the proposed algorithm.

For experimental comparisons, the same population size, 
evaluation budget, benchmark configurations, and performance 
indicator settings should be used as those reported in 
the accompanying manuscript.

## Citation

If this repository is useful to your research, please cite 
the accompanying TDCMOEA manuscript.

The bibliographic information will be updated upon publication.

## Acknowledgments

This implementation is developed based on the PlatEMO platform.

We acknowledge the developers of PlatEMO for providing 
the evolutionary multi-objective optimization framework.

## Contact

For questions, suggestions, or issues related to the 
implementation, please open an issue in this repository.
