# Matlab-Engineering-Projects
MATLAB scripts for numerical mathematics and signal simulation
# Engineering Simulation, Numerical Methods & ODE Integrators (MATLAB)

This repository contains my core self-implemented algorithms in MATLAB, focusing on numerical mathematics, non-linear system modeling, matrix decompositions, and time-integration schemes for Ordinary Differential Equations (ODEs). 

These implementations serve as a solid mathematical and algorithmic foundation for complex engineering simulations, dynamic physical modeling, and signal processing.

---

## 🛠️ Repository Architecture & Key Implementations

### 1. Direct Linear Solvers (`aufgabe_1.m`)
* **Core Algorithms:** Implementation of forward and backward substitution (`vorrueck`) and LR (LU) factorization (`lr`) from scratch.
* **Application:** Foundational linear algebra routines utilized for high-performance matrix inversions and system state estimations.

### 2. Stability Analysis, Tridiagonal Cholesky & SVD (`aufgabe_2.m`)
* **Numerical Benchmarking:** Comparative error analysis of linear solvers (Backslash, LU, and Cholesky) under severely ill-conditioned matrix environments using Hilbert matrices up to $n=13$.
* **Tridiagonal Cholesky Solver:** Optimized $O(n)$ implementation (`tridiagloes`) utilizing structural sparsity.
* **Geometric Transformation via SVD:** Decomposition of a 2D transformation matrix ($A = U \cdot \Sigma \cdot V^\top$) to visualize orthogonal rotations and scaling of geometric profiles.

### 3. Root-Finding & Non-linear System Behavioral Modeling (`aufgabe_3.m`)
* **1D Root-Finding:** Implementation of the Regula Falsi method with error-tolerance criteria.
* **Multi-dimensional Newton-Raphson Solver:** Developed a 2D Newton solver (`newton_2d`) incorporating explicit computation of the system's Jacobian matrix (`J_gesamt`) and residual vectors.
* **Physical Modeling:** Simulating the nonlinear equilibrium positions of a multi-link mass-spring-gravity system, demonstrating an understanding of localized convergence and *basins of attraction*.

### 4. Comprehensive ODE Time-Integration & Orbit Simulation (`aufgabe_4.m`)
* **Initial Value Problem (IVP) Solver Comparison:** Implemented and benchmarked 1st-order and 2nd-order time-marching schemes: *Explizites Eulerverfahren*, *Collatz-Verfahren* (Mittelpunktverfahren), and *Heun-Verfahren* against analytical exact solutions ($y(t) = e^{\sin(t)}$).
* **High-Dimensional Nonlinear ODE System:** Modeled an 8th-order autonomous ODE system governing multi-body gravitational dynamics (Doppelstern-System).
* **Advanced Runge-Kutta Integration:** Resolved orbital state spaces using the classical 4th-order Runge-Kutta method (RK4) via function handles.
* **Real-time Animation:** Generated synchronized 2D orbital trajectory visualizations utilizing optimized graphics handling (`set` properties and `animatedline`) to eliminate memory leaks and ensure code robustness.

---

## 🚀 Software Engineering & Code Hygiene
* **Architecture:** Structured using modular design paradigms (central executive main functions with encapsulated local subfunctions).
* **Robustness:** Integrated graphic object validation (`isvalid`) to handle asynchronous user interruptions during real-time plotting.
* **Academic Plotting Standards:** All figures are optimized for clarity, adhering to strict visual guidelines including explicit grids, defined axes scaling (`axis equal`), contrast line styling, and descriptive legends.
