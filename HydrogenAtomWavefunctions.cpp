#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>

/* The following are the two references used throughout this code:
   Finite differences method: Yew, Alice. “Numerical differentiation: finite differences,” Brown University, 2011,
   	https://www.dam.brown.edu/people/alcyew/handouts/numdiff.pdf.
   LAPACK's dsyev routine: LAPACK DSYEV_ routine: https://www.netlib.org/lapack/explore-
   	html-3.6.1/d2/d8a/group__double_s_yeigen_ga442c43fca5493590f8f26cf42fed4044.html.
*/

extern "C" {
    void dsyev_(char* jobz, char* uplo, int* n, double* a, int* lda,
                double* w, double* work, int* lwork, int* info);
}

int N = 30000;
constexpr double r_max = 30.0;
constexpr double Z = 1.0;
constexpr double hbar = 1.0;
constexpr double m_e = 1.0;
double dr = r_max / (N - 1);
double r_min = dr;

double potential(double r, int l) {
    return -2.0 * Z / r + (l * (l + 1)) / (r * r);
}

void compute_states(int l, int num_states, int start_n, std::ofstream& energy_file, std::ofstream& wavefunction_file, std::vector<std::vector<double>>& wavefunctions) {
    std::vector<double> H(N * N, 0.0);

    for (int i = 0; i < N; ++i) {
        double r = r_min + i * dr;
        double V = potential(r, l);
        double diag = 2.0 / (dr * dr) + V;
        double off_diag = -1.0 / (dr * dr);

        H[i + i * N] = diag;
        if (i > 0) H[i + (i - 1) * N] = off_diag;
        if (i < N - 1) H[i + (i + 1) * N] = off_diag;
    }

    std::vector<double> eigenvalues(N);
    int info;
    char jobz = 'V', uplo = 'L';
    int lda = N, lwork = 3 * N - 1;
    std::vector<double> work(lwork);

    dsyev_(&jobz, &uplo, &N, H.data(), &lda, eigenvalues.data(), work.data(), &lwork, &info);

    if (info > 0) {
        std::cerr << "Eigenvalue computation failed for l = " << l << "!\n";
        return;
    }

    for (int i = 0; i < num_states; ++i)
        energy_file << start_n + i << " " << l << " " << eigenvalues[i] << "\n";

    for (int i = 0; i < N; ++i) {
        double r = r_min + i * dr;
        if (l == 0 && num_states > 2) {
            wavefunctions[i][1] = H[i + 0 * N];  // 1s state
            wavefunctions[i][2] = H[i + 1 * N];  // 2s state
            wavefunctions[i][4] = H[i + 2 * N];  // 3s state
        } else if (l == 1 && num_states > 1) {
            wavefunctions[i][3] = H[i + 0 * N];  // 2p state
            wavefunctions[i][5] = H[i + 1 * N];  // 3p state
        } else if (l == 2 && num_states > 0) {
            wavefunctions[i][6] = H[i + 0 * N];  // 3d state
        }
    }
}

int main() {
    std::ofstream energy_file("HydrogenEnergies.txt");
    std::ofstream wavefunction_file("HydrogenWavefunctions.txt");

    if (!energy_file || !wavefunction_file) {
        std::cerr << "Error: Could not open output files!\n";
        return 1;
    }

    std::vector<std::vector<double>> wavefunctions(N, std::vector<double>(7, 0.0));

    for (int i = 0; i < N; ++i) {
        wavefunctions[i][0] = r_min + i * dr; // r values
    }

    compute_states(0, 3, 1, energy_file, wavefunction_file, wavefunctions);  // 1s (n=1), 2s (n=2), 3s (n=3)
    compute_states(1, 2, 2, energy_file, wavefunction_file, wavefunctions);  // 2p (n=2, l=1), 3p (n=3, l=1)
    compute_states(2, 1, 3, energy_file, wavefunction_file, wavefunctions);  // 3d (n=3, l=2)

    for (const auto& row : wavefunctions) {
        for (double value : row) {
            wavefunction_file << std::scientific << std::setprecision(8) << value << " ";
        }
        wavefunction_file << "\n";
    }

    energy_file.close();
    wavefunction_file.close();

    return 0;
}

