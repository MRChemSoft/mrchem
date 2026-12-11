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

#include "utils/gto_utils/AOFileReader.h"
#include "utils/gto_utils/OrbitalExp.h"

#include <string>
#include <memory>

namespace mrchem {
class OrbitalVector;
namespace gto_utils {
        
/**
 * @brief Class for reading Gaussian Type Orbitals (GTOs) from files.
 */
class GTOFileReader final {
public:
    /**
     * @brief Construct a new GTOFileReader object.
     * @param GTOType The type of GTOs to use (e.g., "dalton", "orca").
     * @param basisFile The path to the atomic orbital basis set file.
     */
    GTOFileReader(const std::string &GTOType, const std::string &basisFile);

    virtual ~GTOFileReader() = default;

    /**
     * @brief Translate all nuclei of the GTO files rigidly.
     * @param shift The translation vector (bohr).
     */
    void translate(const mrcpp::Coord<3> &shift);

    /**
     * @brief Project molecular orbitals from a file.
     * @param Phi The vector of molecular orbitals.
     * @param mo_file The path to the molecular orbital file.
     * @param prec The precision for the projection.
     * @param screen The screening parameter for the GTOs.
     * @param nSpinors The number of spinors to consider.
     */
    void projectMO(OrbitalVector &Phi, const std::string &mo_file, double prec, double screen, size_t nSpinors = 1);

private:
    std::unique_ptr<AOFileReader> reader = nullptr; ///< Pointer to the AOFileReader for reading basis sets

    /**
     * @brief Project the real part of a molecular orbital onto the GTO basis.
     * @param out The output function tree for the projected orbital.
     * @param exp The OrbitalExp object containing the GTO expansion.
     * @param i The index of the molecular orbital to project.
     * @param M The coefficient matrix for the molecular orbitals.
     * @param prec The precision for the projection.
     * @param screen The screening parameter for the GTOs.
     * @return True if the projection was successful, false otherwise.
     */
    bool projectRealPart(mrcpp::FunctionTree<3, double> &out, const OrbitalExp &exp, int i, const DoubleMatrix &M, double prec, double screen);
};

} // namespace gto_utils
} // namespace mrchem