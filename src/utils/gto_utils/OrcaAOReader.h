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

#include <nlohmann/json.hpp>

namespace mrchem {
namespace gto_utils {

/**
 * @brief Reads basis, geometry and MO coefficients from an ORCA JSON file (orca_2json).
 *
 * The file is parsed once. Each JSON shell becomes one spherical AOContraction, in file order. The MO
 * coefficients of the occupied orbitals are reordered from ORCA's in-shell order to OrbitalExp's
 * (p: x, y, z; l >= 2: m = -l..l) and kept per spin block: one block for RHF, alpha and beta for UHF.
 */
class OrcaAOReader final : public AOFileReader {
public:
    /**
     * @brief Construct a new OrcaAOReader object.
     * @param basisFile The path to the ORCA JSON file.
     */
    OrcaAOReader(const std::string &basisFile);

    /**
     * @brief Get the occupied molecular orbital coefficients of one spin.
     * @param MOFile Ignored: the MOs come from the JSON file.
     * @param nMOs The number of occupied orbitals expected.
     * @param spin The spin of the orbitals (SPIN::Paired needs RHF, SPIN::Alpha/Beta need UHF).
     * @param nSpinors Ignored (always one component).
     * @return One nAO x nMOs matrix.
     */
    std::vector<ComplexMatrix> getMOCoefficients(const std::string &MOFile, size_t nMOs, int spin, size_t nSpinors = 1) const override;

private:
    /**
     * @brief Parse the JSON file; aborts on missing keys or wrong types.
     */
    void readBasisFile() override final;

    /**
     * @brief Read nuclei, basis and occupied MOs from the parsed "Molecule" object.
     * @param mol The "Molecule" object of the ORCA JSON file.
     */
    void readMolecule(const nlohmann::json &mol);

    bool restricted = true;           ///< RHF (one MO block) or UHF (alpha and beta blocks)
    std::vector<DoubleMatrix> occMOs; ///< Occupied MO coefficients (nAO x nOcc, OrbitalExp order) per spin block
};

} // namespace gto_utils
} // namespace mrchem
