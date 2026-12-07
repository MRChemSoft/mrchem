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

#pragma once

#include "mrchem.h"
#include "qmfunction_fwd.h"

#include "qmoperators/one_electron/MomentumOperator.h"

namespace mrchem {
namespace orbital {

bool compare(const OrbitalVector &Phi_a, const OrbitalVector &Phi_b);
bool compare(const Orbital &phi_a, const Orbital &phi_b);
int compare_spin(const Orbital &phi_a, const Orbital &phi_b);
int compare_occupation(const Orbital &phi_a, const Orbital &phi_b);

void normalize(Orbital phi);
void orthogonalize(double prec, Orbital &&phi, Orbital psi);

OrbitalVector add(ComplexDouble a, OrbitalVector &Phi_a, ComplexDouble b, OrbitalVector &Phi_b, double prec = -1.0);
OrbitalVector rotate(OrbitalVector &Phi, const ComplexMatrix &U, double prec = -1.0);
OrbitalVector matrix_multiply(OrbitalVector &Phi, const ComplexMatrix &U, double prec = -1.0);

OrbitalVector CopyToComplex(OrbitalVector &Phi);
OrbitalVector deep_copy(OrbitalVector &Phi);
OrbitalVector param_copy(const OrbitalVector &Phi);

OrbitalVector adjoin(OrbitalVector &Phi_a, OrbitalVector &Phi_b);
OrbitalVector disjoin(OrbitalVector &Phi, int spin);

void save_orbitals(OrbitalVector &Phi, const std::string &file, int spin = -1, int text_format = 0);
OrbitalVector load_orbitals(const std::string &file, int n_orbs = -1);

void normalize(OrbitalVector &Phi);
void orthogonalize(double prec, OrbitalVector &Phi);
void orthogonalize(double prec, OrbitalVector &Phi, OrbitalVector &Psi);

ComplexMatrix calc_lowdin_matrix(OrbitalVector &Phi);
ComplexMatrix calc_overlap_matrix(OrbitalVector &BraKet);
ComplexMatrix calc_overlap_matrix(OrbitalVector &Bra, OrbitalVector &Ket);

ComplexMatrix localize(double prec, OrbitalVector &Phi, ComplexMatrix &F);
ComplexMatrix diagonalize(double prec, OrbitalVector &Phi, ComplexMatrix &F);
ComplexMatrix orthonormalize(double prec, OrbitalVector &Phi, ComplexMatrix &F);

int size_empty(const OrbitalVector &Phi);
int size_occupied(const OrbitalVector &Phi);
int size_singly(const OrbitalVector &Phi);
int size_doubly(const OrbitalVector &Phi);
int size_paired(const OrbitalVector &Phi);
int size_alpha(const OrbitalVector &Phi);
int size_beta(const OrbitalVector &Phi);
int get_multiplicity(const OrbitalVector &Phi);
double get_electron_number(const OrbitalVector &Phi, int spin = SPIN::Paired);
int start_index(const OrbitalVector &Phi, int spin);
int get_n_nodes(const OrbitalVector &Phi, bool avg = false);
int get_size_nodes(const OrbitalVector &Phi, bool avg = false);
bool orbital_vector_is_sane(const OrbitalVector &Phi);

void set_spins(OrbitalVector &Phi, const IntVector &spins);
void set_occupations(OrbitalVector &Phi, const DoubleVector &occ);

IntVector get_spins(const OrbitalVector &Phi);
DoubleVector get_occupations(const OrbitalVector &Phi);
DoubleVector get_norms(const OrbitalVector &Phi);
DoubleVector get_squared_norms(const OrbitalVector &Phi);
DoubleVector calc_eigenvalues(const OrbitalVector &Phi, const ComplexMatrix &F_mat);
ComplexVector get_integrals(const OrbitalVector &Phi);

double l2_inner_product(OrbitalVector &Phi, OrbitalVector &Psi);
double h1_inner_product(OrbitalVector &Phi, OrbitalVector &Psi, MomentumOperator &nabla);
double h1_norm(OrbitalVector &Phi, MomentumOperator &nabla);
double h1_inner_product(mrcpp::CompFunction<3> &phi, mrcpp::CompFunction<3> &psi, MomentumOperator &nabla);
OrbitalVector project_to_horizontal(OrbitalVector &direction, OrbitalVector &Phi, MomentumOperator &nabla, double prec = -1.0);
OrbitalVector project_to_horizontal(OrbitalVector &direction, OrbitalVector &Phi, OrbitalVector &one_minus_laplacian_Phi, double prec = -1.0);

void print(const OrbitalVector &Phi);
int print_size_nodes(const OrbitalVector &Phi, const std::string &txt = "", bool all = true, int plevel = 0);
void saveOrbital(const std::string &file, const Orbital &orb, int text_format = 0);
void saveOrbital(const std::string &file, mrcpp::CompFunction<3> &orb, int text_format = 0);
void loadOrbital(const std::string &file, Orbital &orb);

} // namespace orbital
} // namespace mrchem
