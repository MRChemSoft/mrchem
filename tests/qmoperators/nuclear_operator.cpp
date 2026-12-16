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

#include <cmath>

#include "catch2/catch_all.hpp"

#include "MRCPP/MWOperators"

#include "mrchem.h"

#include "analyticfunctions/HydrogenFunction.h"
#include "analyticfunctions/NuclearGradientFunction.h"
#include "chemistry/Nucleus.h"
#include "pseudopotential/PPNucleus.h"
#include "qmfunctions/Orbital.h"
#include "qmfunctions/orbital_utils.h"
#include "qmoperators/one_electron/NuclearOperator.h"

using namespace mrchem;
using namespace orbital;

namespace nuclear_potential {

TEST_CASE("PointNucleusHFYGB", "[nuclear_operator]") {
    const double prec = 1.0e-3;
    const double thrs = prec * prec;

    const int nShells = 2;
    std::vector<int> ns;
    std::vector<int> ls;
    std::vector<int> ms;

    OrbitalVector Phi;
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                ns.push_back(n);
                ls.push_back(l);
                ms.push_back(m);
                Phi.push_back(Orbital(SPIN::Paired));
            }
        }
    }
    Phi.distribute();

    for (size_t i = 0; i < Phi.size(); i++) {
        HydrogenFunction f(ns[i], ls[i], ms[i]);
        if (mrcpp::mpi::my_func(Phi[i])) mrcpp::project(Phi[i], f, prec);
    }

    // reference values for hydrogen eigenfunctions
    int i = 0;
    DoubleVector E_P(Phi.size());
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        double E_n = 1.0 / (2.0 * n * n); // E_n = Z^2/(2*n^2)
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                E_P(i++) = -2.0 * E_n; // virial theorem: 2<E_K> = -<E_P>
            }
        }
    }

    Nuclei nucs;
    nucs.push_back("H", {0.0, 0.0, 0.0});
    NuclearOperator V(nucs, prec, -1.0, false, "point_like");

    V.setup(prec);
    SECTION("apply") {
        Orbital Vphi_0 = V(Phi[0]);
        ComplexDouble V_00 = mrcpp::dot(Phi[0], Vphi_0);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("vector apply") {
        OrbitalVector VPhi = V(Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            ComplexDouble V_ii = mrcpp::dot(Phi[i], VPhi[i]);
            if (mrcpp::mpi::my_func(Phi[i])) {
                REQUIRE(V_ii.real() == Catch::Approx(E_P(i)).epsilon(prec));
                REQUIRE(V_ii.imag() < thrs);
            } else {
                REQUIRE(V_ii.real() < thrs);
                REQUIRE(V_ii.imag() < thrs);
            }
        }
    }
    SECTION("expectation value") {
        ComplexDouble V_00 = V(Phi[0], Phi[0]);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("expectation matrix ") {
        ComplexMatrix v = V(Phi, Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            REQUIRE(v(i, i).real() == Catch::Approx(E_P(i)).epsilon(prec));
            REQUIRE(v(i, i).imag() < thrs);
        }
    }
    V.clear();
}

TEST_CASE("PointNucleusParabola", "[nuclear_operator]") {
    const double prec = 1.0e-3;
    const double thrs = prec * prec;

    const int nShells = 2;
    std::vector<int> ns;
    std::vector<int> ls;
    std::vector<int> ms;

    OrbitalVector Phi;
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                ns.push_back(n);
                ls.push_back(l);
                ms.push_back(m);
                Phi.push_back(Orbital(SPIN::Paired));
            }
        }
    }
    Phi.distribute();

    for (size_t i = 0; i < Phi.size(); i++) {
        HydrogenFunction f(ns[i], ls[i], ms[i]);
        if (mrcpp::mpi::my_func(Phi[i])) mrcpp::project(Phi[i], f, prec);
    }

    // reference values for hydrogen eigenfunctions
    int i = 0;
    DoubleVector E_P(Phi.size());
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        double E_n = 1.0 / (2.0 * n * n); // E_n = Z^2/(2*n^2)
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                E_P(i++) = -2.0 * E_n; // virial theorem: 2<E_K> = -<E_P>
            }
        }
    }

    Nuclei nucs;
    nucs.push_back("H", {0.0, 0.0, 0.0});
    NuclearOperator V(nucs, prec, -1.0, false, "point_parabola");

    V.setup(prec);
    SECTION("apply") {
        Orbital Vphi_0 = V(Phi[0]);
        ComplexDouble V_00 = mrcpp::dot(Phi[0], Vphi_0);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("vector apply") {
        OrbitalVector VPhi = V(Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            ComplexDouble V_ii = mrcpp::dot(Phi[i], VPhi[i]);
            if (mrcpp::mpi::my_func(Phi[i])) {
                REQUIRE(V_ii.real() == Catch::Approx(E_P(i)).epsilon(prec));
                REQUIRE(V_ii.imag() < thrs);
            } else {
                REQUIRE(V_ii.real() < thrs);
                REQUIRE(V_ii.imag() < thrs);
            }
        }
    }
    SECTION("expectation value") {
        ComplexDouble V_00 = V(Phi[0], Phi[0]);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("expectation matrix ") {
        ComplexMatrix v = V(Phi, Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            REQUIRE(v(i, i).real() == Catch::Approx(E_P(i)).epsilon(prec));
            REQUIRE(v(i, i).imag() < thrs);
        }
    }
    V.clear();
}

TEST_CASE("PointNucleusMinimum", "[nuclear_operator]") {
    const double prec = 1.0e-3;
    const double thrs = prec * prec;

    const int nShells = 2;
    std::vector<int> ns;
    std::vector<int> ls;
    std::vector<int> ms;

    OrbitalVector Phi;
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                ns.push_back(n);
                ls.push_back(l);
                ms.push_back(m);
                Phi.push_back(Orbital(SPIN::Paired));
            }
        }
    }
    Phi.distribute();

    for (size_t i = 0; i < Phi.size(); i++) {
        HydrogenFunction f(ns[i], ls[i], ms[i]);
        if (mrcpp::mpi::my_func(Phi[i])) mrcpp::project(Phi[i], f, prec);
    }

    // reference values for hydrogen eigenfunctions
    int i = 0;
    DoubleVector E_P(Phi.size());
    for (int n = 1; n <= nShells; n++) {
        int L = n;
        double E_n = 1.0 / (2.0 * n * n); // E_n = Z^2/(2*n^2)
        for (int l = 0; l < L; l++) {
            int M = 2 * l + 1;
            for (int m = 0; m < M; m++) {
                E_P(i++) = -2.0 * E_n; // virial theorem: 2<E_K> = -<E_P>
            }
        }
    }

    Nuclei nucs;
    nucs.push_back("H", {0.0, 0.0, 0.0});
    NuclearOperator V(nucs, prec, -1.0, false, "point_minimum");

    V.setup(prec);
    SECTION("apply") {
        Orbital Vphi_0 = V(Phi[0]);
        ComplexDouble V_00 = mrcpp::dot(Phi[0], Vphi_0);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("vector apply") {
        OrbitalVector VPhi = V(Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            ComplexDouble V_ii = mrcpp::dot(Phi[i], VPhi[i]);
            if (mrcpp::mpi::my_func(Phi[i])) {
                REQUIRE(V_ii.real() == Catch::Approx(E_P(i)).epsilon(prec));
                REQUIRE(V_ii.imag() < thrs);
            } else {
                REQUIRE(V_ii.real() < thrs);
                REQUIRE(V_ii.imag() < thrs);
            }
        }
    }
    SECTION("expectation value") {
        ComplexDouble V_00 = V(Phi[0], Phi[0]);
        if (mrcpp::mpi::my_func(Phi[0])) {
            REQUIRE(V_00.real() == Catch::Approx(E_P(0)).epsilon(prec));
            REQUIRE(V_00.imag() < thrs);
        } else {
            REQUIRE(V_00.real() < thrs);
            REQUIRE(V_00.imag() < thrs);
        }
    }
    SECTION("expectation matrix ") {
        ComplexMatrix v = V(Phi, Phi);
        for (size_t i = 0; i < Phi.size(); i++) {
            REQUIRE(v(i, i).real() == Catch::Approx(E_P(i)).epsilon(prec));
            REQUIRE(v(i, i).imag() < thrs);
        }
    }
    V.clear();
}

TEST_CASE("PPNucleus", "[nuclear_operator]") {
    auto make_pp = [](double zeff, double alpha) {
        nlohmann::json pp = {{"zeff", zeff},
                             {"zion", 11.0},
                             {"local", {{"rloc", 1.0}, {"nloc", 1}, {"alpha_pp", alpha}, {"c", {-0.5}}}},
                             {"nonlocal", {{"nsep", 0}, {"rl", nlohmann::json::array()}, {"dim_h", nlohmann::json::array()}, {"h", nlohmann::json::array()}}}};
        return std::make_shared<PseudopotentialData>(nlohmann::json{{"pseuodopotential", pp}});
    };
    Nuclei nucs;
    nucs.push_back("Na", {0.0, 0.0, 0.0}, make_pp(1.0, 0.7));
    nucs.push_back("Na", {1.0, 0.0, 0.0}, make_pp(2.0, 0.9));

    // A rank that only projects the second nucleus must use the pseudopotential of that nucleus
    PPNucleus f(nucs);
    f.push_back(nucs[1], 0.0, 0.0);

    Nuclei second;
    second.push_back(nucs[1]);
    PPNucleus f_ref(second);
    f_ref.push_back(second[0], 0.0, 0.0);

    mrcpp::Coord<3> r{0.3, 0.2, 0.1};
    REQUIRE(f.evalf(r) == Catch::Approx(f_ref.evalf(r)));
}

TEST_CASE("NuclearGradientFunction", "[nuclear_operator]") {
    // Z = 1, c = 1, nucleus at the origin: x-component at (s, 0, 0) is du/dr(s) of the smoothed Coulomb potential
    NuclearGradientFunction f(0, 1.0, {0.0, 0.0, 0.0}, 1.0);
    auto du_dr = [&f](double s) { return f.evalf({s, 0.0, 0.0}); };

    SECTION("matches reference values on both sides of the series threshold 0.01") {
        // reference values from mpmath
        std::vector<std::pair<double, double>> ref = {{1.0e-6, -2.5200468065035998e-05},
                                                      {1.0e-3, -2.5200370949492392e-02},
                                                      {5.0e-3, -1.2599020144933316e-01},
                                                      {1.0e-2, -2.5190758410771178e-01},
                                                      {2.0e-2, -5.0323305166792006e-01}};
        for (auto &[s, val] : ref) REQUIRE(du_dr(s) == Catch::Approx(val).epsilon(1.0e-12));
    }
    SECTION("is continuous at the series threshold") {
        double below = du_dr(std::nextafter(0.01, 0.0));
        double above = du_dr(std::nextafter(0.01, 1.0));
        REQUIRE(below == Catch::Approx(above).epsilon(1.0e-12));
    }
}

} // namespace nuclear_potential
