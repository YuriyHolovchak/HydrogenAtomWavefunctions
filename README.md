# Hydrogen Atom – Radial Wavefunctions and Energy Eigenvalues

## Overview

This project implements a numerical solution of the hydrogen atom's radial Schrödinger equation using C++.

The simulation calculates the energy eigenvalues and corresponding radial wavefunctions for six selected hydrogen atom states:

- 1s
- 2s
- 3s
- 2p
- 3p
- 3d

The radial Schrödinger equation is discretized using the **finite difference method**, resulting in a real symmetric tridiagonal Hamiltonian matrix. Its eigenvalues and eigenvectors are calculated using the LAPACK DSYEV routine.

The program exports the calculated energy eigenvalues and radial wavefunction data into text files for further analysis and visualization.

The project combines concepts from quantum mechanics, numerical differentiation, matrix eigenvalue decomposition, and scientific computing.

## 1. Physical Model

The hydrogen atom consists of an electron bound to a positively charged nucleus through the Coulomb interaction.

In this implementation, the hydrogen atom is described using a central Coulomb potential with nuclear charge number:

```text
Z = 1
```

The calculation is performed in atomic units, with the reduced Planck constant and electron mass set to unity:

```text
hbar = 1
m_e = 1
```

The radial Schrödinger equation is solved independently for different orbital angular momentum quantum numbers.

### 1.1 Radial Schrödinger Equation

The implementation solves the radial equation for the reduced radial wavefunction u(r), related to the conventional radial wavefunction R(r) by:

```text
u(r) = r * R(r)
```

In atomic units, the radial eigenvalue equation multiplied by two is:

```text
-d^2u/dr^2 + [l(l+1)/r^2 - 2Z/r] * u = lambda * u
```

where:

- r is the radial coordinate.
- l is the orbital angular momentum quantum number.
- Z is the nuclear charge number.
- u(r) is the reduced radial wavefunction.
- lambda is the eigenvalue of the Hamiltonian used in the implementation.

The effective radial potential consists of two contributions:

1. The attractive Coulomb potential.
2. The centrifugal term associated with angular momentum.

The potential implemented in the source code is:

```text
V(r) = -2Z/r + l(l+1)/r^2
```

The centrifugal contribution becomes larger for higher values of l, influencing the radial distribution of the corresponding quantum states.

### 1.2 Physical Constants and Units

The implementation uses the following parameters:

| Parameter | Value | Description |
|---|---:|---|
| Z | 1 | Hydrogen nuclear charge |
| hbar | 1 | Reduced Planck constant in atomic units |
| m_e | 1 | Electron mass in atomic units |
| r_max | 30 | Maximum radial scale in atomic units |
| N | 30,000 | Number of radial grid points |

The radial coordinate is expressed in Bohr radii, and the energy scale is based on atomic units.

The Bohr radius and Hartree are the natural length and energy units of the hydrogen atom in this convention.

## 2. Finite Difference Method

The radial Schrödinger equation is discretized using the finite difference method.

Instead of solving the differential equation directly, the second derivative is approximated using neighboring grid points.

For a uniformly spaced radial grid, the second derivative is approximated by:

```text
d^2u/dr^2 ≈ [u(i+1) - 2u(i) + u(i-1)] / dr^2
```

where dr is the radial grid spacing.

Substituting this approximation into the radial Schrödinger equation produces a matrix eigenvalue problem:

```text
H * u = lambda * u
```

The resulting Hamiltonian matrix is tridiagonal, with nonzero elements along its main diagonal and the two adjacent diagonals.

### 2.1 Radial Grid

The simulation uses:

```text
N = 30,000
r_max = 30
dr = r_max / (N - 1)
r_min = dr
```

The radial grid coordinates are calculated using:

```text
r(i) = r_min + i * dr
```

for indices from 0 to N-1.

The grid begins at a positive radial coordinate instead of zero, avoiding the singularity in the Coulomb potential at the origin.

The resulting radial spacing is approximately 0.001 atomic units.

### 2.2 Hamiltonian Matrix

The Hamiltonian matrix is constructed using finite difference approximations.

The diagonal elements are:

```text
H(i,i) = 2/dr^2 + V(r_i)
```

The off-diagonal elements are:

```text
H(i,i-1) = -1/dr^2
H(i,i+1) = -1/dr^2
```

All remaining elements are zero.

The matrix is real, symmetric, and tridiagonal.

A separate Hamiltonian matrix is constructed for each orbital angular momentum quantum number.

## 3. Energy Eigenvalues and LAPACK

Once the Hamiltonian matrix has been constructed, the program solves its eigenvalue problem using the LAPACK routine **DSYEV**.

The mathematical problem is:

```text
H * u_n = lambda_n * u_n
```

where:

- H is the discretized Hamiltonian matrix.
- lambda_n is an energy eigenvalue.
- u_n is the corresponding discrete radial eigenvector.

### 3.1 LAPACK Configuration

The implementation uses the following DSYEV configuration:

| Parameter | Value | Purpose |
|---|---|---|
| JOBZ | 'V' | Calculate eigenvalues and eigenvectors |
| UPLO | 'L' | Use the lower triangular portion of the symmetric matrix |
| N | 30,000 | Matrix dimension |
| LDA | 30,000 | Leading matrix dimension |
| LWORK | 3N - 1 | Workspace allocated for the solver |

The eigenvalues are returned in ascending order, while the corresponding eigenvectors are stored in the columns of the overwritten Hamiltonian matrix.

The program uses these eigenvectors to reconstruct the radial wavefunctions.

### 3.2 Energy Convention

An important detail of the implementation is that the radial Schrödinger equation has been multiplied by two before constructing the Hamiltonian.

Consequently, the eigenvalues returned by DSYEV correspond to twice the conventional hydrogen energy eigenvalues in Hartree units.

The physical energy is therefore obtained using:

```text
E_physical = lambda / 2
```

For hydrogen, the theoretical bound-state energies are:

```text
E_n = -1 / (2 * n^2) Hartree
```

The corresponding eigenvalues of the matrix constructed in this program are expected to approach:

```text
lambda_n = -1 / n^2
```

These are theoretical reference values rather than measured simulation results. The numerical eigenvalues are affected by the finite radial grid and the computational boundary.

## 4. Calculated Quantum States

The program calculates six radial states using three different angular momentum configurations.

| State | Principal quantum number n | Angular momentum l |
|---|---:|---:|
| 1s | 1 | 0 |
| 2s | 2 | 0 |
| 3s | 3 | 0 |
| 2p | 2 | 1 |
| 3p | 3 | 1 |
| 3d | 3 | 2 |

The calculations are performed in three separate calls:

```text
compute_states(0, 3, 1, ...)
compute_states(1, 2, 2, ...)
compute_states(2, 1, 3, ...)
```

For each angular momentum value, the lowest corresponding eigenvalues and eigenvectors are selected.

This allows the program to calculate multiple radial states without requiring a separate implementation for each quantum state.

## 5. Radial Wavefunction Reconstruction

The eigenvectors obtained from the Hamiltonian matrix represent the discretized reduced radial wavefunctions.

The program extracts the eigenvectors corresponding to the selected energy levels and stores them in a two-dimensional array.

The relationship between the reduced radial wavefunction and the conventional radial wavefunction is:

```text
u_nl(r) = r * R_nl(r)
```

where R_nl(r) is the conventional radial wavefunction.

The corresponding radial probability density is proportional to:

```text
P(r) = |u_nl(r)|^2
```

The radial probability of finding the electron between two radii is obtained by integrating the squared magnitude of the reduced radial wavefunction over that interval.

The implementation exports the discrete eigenvector components directly. It does not explicitly rescale them for continuum normalization or divide them by r to obtain R_nl(r).

Consequently, the exported wavefunction columns should be interpreted as discrete reduced-radial eigenvectors rather than automatically normalized physical radial wavefunctions.

### 5.1 Wavefunction Data Organization

The program stores seven values for each radial grid point:

| Column | Description |
|---|---|
| 1 | Radial coordinate r |
| 2 | 1s reduced radial eigenvector |
| 3 | 2s reduced radial eigenvector |
| 4 | 2p reduced radial eigenvector |
| 5 | 3s reduced radial eigenvector |
| 6 | 3p reduced radial eigenvector |
| 7 | 3d reduced radial eigenvector |

The first column contains the radial coordinates, while the remaining six columns contain the corresponding eigenvector components.

## 6. Output and Data Export

The program generates two output files.

### 6.1 HydrogenEnergies.txt

Contains the calculated energy eigenvalues.

Each row contains three values:

| Column | Description |
|---|---|
| 1 | Principal quantum number n |
| 2 | Orbital angular momentum quantum number l |
| 3 | Calculated Hamiltonian eigenvalue lambda |

The file contains six rows corresponding to the following states:

- 1s
- 2s
- 3s
- 2p
- 3p
- 3d

The exported eigenvalues use the doubled-Hamiltonian convention described earlier. Divide the values by two to obtain the conventional energies in Hartree.

### 6.2 HydrogenWavefunctions.txt

Contains the radial coordinates and the six corresponding reduced radial eigenvectors.

The file contains 30,000 rows, with seven space-separated values per row.

The values are written using scientific notation with eight digits after the decimal point.

Both output files are generated in the current working directory.

The exported data can be imported into external plotting or numerical analysis software for visualization and further investigation.

## 7. Implementation Details

The project is written in C++ and uses the standard library together with LAPACK.

Its main components include:

**`potential()`**

Calculates the effective radial potential, including the Coulomb attraction and centrifugal contribution.

**`compute_states()`**

Constructs the Hamiltonian matrix for a specified orbital angular momentum quantum number, solves the eigenvalue problem, exports the energy levels, and stores the selected eigenvectors.

**LAPACK DSYEV**

Calculates the eigenvalues and eigenvectors of the real symmetric Hamiltonian matrix.

**Main function**

Initializes the radial grid, performs the calculations for l = 0, 1, and 2, and exports the radial wavefunction data.

The implementation uses:

- C++ object-oriented and procedural programming.
- Finite difference discretization.
- Radial Schrödinger equation.
- Symmetric matrix construction.
- LAPACK eigenvalue decomposition.
- Numerical radial wavefunction reconstruction.
- Scientific data export.

## 8. Requirements

The project requires:

- C++ compiler supporting C++11 or later.
- LAPACK library.
- BLAS library.
- Standard C++ library.

Unlike projects relying exclusively on the C++ standard library, this implementation requires external numerical libraries.

## 9. Compilation and Execution

### Linux

Install the LAPACK and BLAS development libraries on Ubuntu or Debian:

```bash
sudo apt update
sudo apt install g++ liblapack-dev libblas-dev
```

Compile the project from the repository directory:

```bash
g++ -std=c++11 -O2 HydrogenAtomWavefunctions.cpp -llapack -lblas -o hydrogen_atom_wavefunctions
```

Run the executable:

```bash
./hydrogen_atom_wavefunctions
```

The program generates:

- `HydrogenEnergies.txt`
- `HydrogenWavefunctions.txt`

in the current working directory.

**Platform note:** The source calls the Fortran LAPACK symbol `dsyev_` directly. Its symbol naming and calling convention must be compatible with the installed LAPACK implementation. Other operating systems or LAPACK distributions may require different linking or an appropriate LAPACK C interface.

## 10. Numerical Considerations and Limitations

Several implementation details are important when interpreting the calculated results.

- The calculation uses a finite radial domain rather than an infinite spatial domain.
- The radial grid starts at a positive radius to avoid evaluating the singular Coulomb potential at r = 0.
- The radial grid is constructed using r_min = dr and N points, so its final sampled coordinate is slightly greater than the configured r_max.
- The finite difference approximation introduces discretization errors that depend on the grid spacing.
- The Hamiltonian is stored as a dense matrix, despite containing only three nonzero diagonals.
- The DSYEV routine calculates the complete eigenvalue spectrum and all eigenvectors, even though only a small number of the lowest states are needed.
- The eigenvectors are exported without explicit continuum normalization or conversion from reduced radial functions to conventional radial functions.
- The numerical eigenvalues must be divided by two to obtain the conventional hydrogen energy values in Hartree because of the doubled-Hamiltonian formulation.

### Computational considerations

With N = 30,000, a dense N × N matrix containing double-precision values requires approximately:

```text
30,000 * 30,000 * 8 bytes
= 7,200,000,000 bytes
= 7.2 GB
```

The program allocates a separate dense Hamiltonian matrix for each angular momentum calculation.

Furthermore, DSYEV uses a dense symmetric eigensolver. Its computational cost grows approximately as:

```text
O(N^3)
```

This makes the current implementation computationally expensive, particularly because the matrix is tridiagonal and only a few of its lowest eigenpairs are required.

A more efficient implementation could use specialized symmetric tridiagonal eigenvalue routines or iterative eigensolvers capable of calculating only the required eigenvalues and eigenvectors.

## 11. Project Structure

The repository is organized as follows:

```text
HydrogenAtomWavefunctions/
├── README.md
├── HydrogenAtomWavefunctions.cpp
└── Hydrogen Atom Radial Wavefunctions and Energy Values Poster.pptx
```

The PowerPoint poster accompanies the source code as supporting project material.

## 12. References

1. A. Yew, "Numerical Differentiation: Finite Differences," Brown University, 2011.

   https://www.dam.brown.edu/people/alcyew/handouts/numdiff.pdf

2. LAPACK, "DSYEV: Computes All Eigenvalues and, Optionally, Eigenvectors of a Real Symmetric Matrix."

   https://www.netlib.org/lapack/explore-html-3.6.1/d2/d8a/group__double_s__yeigen_ga442c43fca5493590f8f26cf42fed4044.html

---

**Technologies and concepts:** C++ | Quantum Mechanics | Hydrogen Atom | Radial Schrödinger Equation | Finite Difference Method | Hamiltonian Matrix | Eigenvalue Decomposition | LAPACK | BLAS | Atomic Units | Quantum Wavefunctions | Scientific Computing
