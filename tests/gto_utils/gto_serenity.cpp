/*
 * MRChem, a numerical real-space code for molecular electronic structure
 * calculations within the self-consistent field (SCF) approximations of quantum
 * chemistry (Hartree-Fock and Density Functional Theory).
 * Copyright (C) 2023 Stig Rune Jensen, Luca Frediani, Peter Wind and contributors.
 *
 * This file is part of MRChem.
 *
 * MRChem is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * MRChem is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with MRChem.  If not, see <https://www.gnu.org/licenses/>.
 *
 * For information on the complete list of contributors to MRChem, see:
 * <https://mrchem.readthedocs.io/>
 */

#include "catch2/catch_all.hpp"

#include "mrchem.h"
#include "utils/gto_utils/OrbitalExp.h"
#include "utils/gto_utils/SerenityAOReader.h"

#include <H5Cpp.h>

#include <algorithm>
#include <fstream>

using namespace mrchem;
using namespace mrchem::gto_utils;

namespace gto_serenity {

/** @brief AO overlap matrix of the reader's basis, analytic from MRChem's AO expansions (unit coefficient vectors). */
DoubleMatrix calc_ao_overlap(AOFileReader &reader) {
    OrbitalExp gtoExp(reader);
    int nAO = gtoExp.size();
    std::vector<mrcpp::GaussExp<3>> ao;
    for (int i = 0; i < nAO; i++) ao.push_back(gtoExp.getAO(i));
    DoubleMatrix S(nAO, nAO);
    for (int i = 0; i < nAO; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (size_t a = 0; a < ao[i].size(); a++)
                for (size_t b = 0; b < ao[j].size(); b++) s += ao[i].getFunc(a).calcOverlap(ao[j].getFunc(b));
            S(i, j) = s;
            S(j, i) = s;
        }
    }
    return S;
}

/** @brief Two-dimensional dataset of a Serenity HDF5 file (stored row-major with dims (rows, cols)). */
DoubleMatrix read_h5_matrix(const std::string &fileName, const std::string &name) {
    H5::H5File file(fileName, H5F_ACC_RDONLY);
    H5::DataSet ds = file.openDataSet(name);
    hsize_t dims[2];
    ds.getSpace().getSimpleExtentDims(dims);
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> M(dims[0], dims[1]);
    ds.read(M.data(), H5::PredType::NATIVE_DOUBLE);
    return M;
}

/** @brief Absolute values of all entries of a matrix, sorted (invariant under AO permutations and sign changes). */
DoubleVector sorted_abs(const DoubleMatrix &M) {
    DoubleVector v = Eigen::Map<const DoubleVector>(M.data(), M.size()).cwiseAbs();
    std::sort(v.data(), v.data() + v.size());
    return v;
}

/**
 * @brief Check one Serenity system of the test data.
 * @param name System name: files serenity_h2o/<name>.*
 * @param nAO Expected number of AOs
 * @param restricted RHF (true) or UHF (false) data
 * @param tol Tolerance for max|C^T S C - 1|: the reader converts Angstrom with CODATA 2018, Serenity used
 *            CODATA 2022 (6.8e-10 relative), which changes S by ~1e-9, amplified by 1/s_min (s_min = smallest
 *            overlap eigenvalue). Measured 2.7e-9 (TZVP spherical), 3.4e-9 (TZVP Cartesian), 9.7e-9 (QZVP),
 *            2.9e-8 (cc-pV5Z); tol = 10x that.
 * @param checkDensity Compare the selected orbitals with Serenity's density matrix (<name>.dmat.*.h5); the MO
 *                     selection does not depend on the basis, so the TZVP spherical systems cover it.
 */
void check_system(const std::string &name, int nAO, bool restricted, double tol, bool checkDensity = false) {
    const std::string dir = "serenity_h2o/";
    SerenityAOReader reader(dir + name + ".settings");

    // Nuclei: xyz file (Angstrom) in MRChem's bohr
    std::ifstream xyz(dir + name + ".xyz");
    std::string line;
    int nAtoms;
    xyz >> nAtoms;
    std::getline(xyz, line);
    std::getline(xyz, line);
    REQUIRE(reader.getNNuclei() == 3);
    REQUIRE(nAtoms == 3);
    for (int k = 0; k < nAtoms; k++) {
        std::string symbol;
        mrcpp::Coord<3> r;
        xyz >> symbol >> r[0] >> r[1] >> r[2];
        mrcpp::Coord<3> R = reader.getNucleus(k)->getCoord();
        for (int d = 0; d < 3; d++) REQUIRE(R[d] == Catch::Approx(r[d] * 1.8897261246257702).margin(1.0e-12));
    }

    DoubleMatrix S = calc_ao_overlap(reader);
    REQUIRE(S.rows() == nAO);

    std::vector<int> spins = restricted ? std::vector<int>{SPIN::Paired} : std::vector<int>{SPIN::Alpha, SPIN::Beta};
    for (int spin : spins) {
        // Orthonormality of all orbitals with S from MRChem's AOs: checks AO order, signs and normalisation
        auto [C, eps] = reader.readCoefficients(spin);
        REQUIRE(C.rows() == nAO);
        REQUIRE(C.cols() == nAO);
        REQUIRE(std::is_sorted(eps.data(), eps.data() + eps.size())); // MOs in ascending energy
        DoubleMatrix E = C.transpose() * S * C - DoubleMatrix::Identity(nAO, nAO);
        REQUIRE(E.cwiseAbs().maxCoeff() < tol);
        if (not checkDensity) continue;

        // MO selection: occupied orbitals (H2O 5; H2O+ 5 alpha, 4 beta) reproduce Serenity's density matrix
        // (in Serenity's AO order, so compared through invariants of the AO permutation)
        int nOcc = (spin == SPIN::Beta) ? 4 : 5;
        double occ = restricted ? 2.0 : 1.0;
        std::string suffix = restricted ? "" : (spin == SPIN::Alpha) ? "_alpha" : "_beta";
        std::vector<ComplexMatrix> Csel = reader.getMOCoefficients("", nOcc, spin);
        REQUIRE(Csel.size() == 1);
        REQUIRE(Csel[0].cols() == nOcc);
        DoubleMatrix Cocc = Csel[0].real();
        DoubleMatrix D = occ * Cocc * Cocc.transpose();
        DoubleMatrix Dser = read_h5_matrix(dir + name + ".dmat." + (restricted ? "res" : "unres") + ".h5", "densityMatrix" + suffix);
        REQUIRE((sorted_abs(D) - sorted_abs(Dser)).cwiseAbs().maxCoeff() < 1.0e-12);
    }
}

TEST_CASE("Serenity GTO reader", "[gto_serenity]") {
    SECTION("RHF spherical") {
        check_system("h2o_rhf", 43, true, 3.0e-8, true);
    }
    SECTION("UHF spherical") {
        check_system("h2o_uhf", 43, false, 3.0e-8, true);
    }
    SECTION("RHF Cartesian") {
        check_system("h2o_cart", 48, true, 4.0e-8);
    }
    SECTION("RHF spherical, g shells (def2-QZVP)") {
        check_system("h2o_qzvp", 117, true, 1.0e-7);
    }
    SECTION("RHF spherical, h shells (cc-pV5Z)") {
        check_system("h2o_5z", 201, true, 3.0e-7);
    }
}

} // namespace gto_serenity
