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
#include "utils/gto_utils/AOFileReader.h"

#include <filesystem>
#include <map>
#include <utility>

namespace mrchem {
namespace gto_utils {

/**
 * @class SerenityAOReader
 * @brief Reads a converged Serenity SCF (one Serenity system) as GTO initial guess.
 *
 * Input is the system's `<NAME>.settings` file. Geometry comes from `<NAME>.xyz` (Angstrom) and
 * the basis from the Turbomole-format file named by the `LABEL` setting, looked up first next to
 * the `.settings` file, then in `BASISLIBPATH`. The MO coefficients come from `<NAME>.orbs.res.h5`
 * (restricted) or `<NAME>.orbs.unres.h5` (unrestricted); all files must carry the system's ID.
 *
 * AO conventions: Serenity uses libint's order. Shells come atom by atom in file order and contraction
 * by contraction; Cartesian components are ordered as in MRChem; spherical shells are real solid
 * harmonics m = -l..l without Condon-Shortley phase, as in MRChem's OrbitalExp, except p shells, which
 * Serenity orders (y, z, x) and MRChem (x, y, z). aoReordering applies this permutation to the rows of C.
 * Validated against Serenity HF energies: spherical s to h shells, Cartesian s to f shells.
 *
 * The `.xyz` coordinates are converted with MRChem's Angstrom-to-bohr factor (CODATA 2018), Serenity
 * 1.6.3 uses CODATA 2022: the nuclei differ by 7e-10 relative (nuclear repulsion by 6e-9 Eh for H2O),
 * which is negligible for a guess.
 *
 * Aborts, naming the file, on: missing settings, geometry, basis or orbital file (with a hint if only
 * Serenity's unconverged `tmp.orbs` file exists); file name stem other than `NAME`; ID mismatch; ghost
 * atoms; element missing in the basis file; ECP elements; truncated or extended basis (`<NAME>.basis.h5`);
 * angular momentum > 6; negative `SPIN`; restricted/unrestricted mismatch with the MRChem input; electron
 * count other than given by Serenity's `CHARGE` and `SPIN`; wrong matrix dimensions; non-finite orbital
 * energies among the orbitals read; HDF5 errors.
 */
class SerenityAOReader final : public AOFileReader {
public:
    /**
     * @brief Construct a new SerenityAOReader object.
     * @param settingsFile The path to the `<NAME>.settings` file of the Serenity system.
     */
    SerenityAOReader(const std::string &settingsFile);

    /**
     * @brief Get the molecular orbital coefficients of one spin.
     * @param MOFile Ignored: the MOs come from the system's `.orbs` file.
     * @param nMOs The number of orbitals to read.
     * @param spin The spin of the orbitals (SPIN::Paired needs RHF, SPIN::Alpha/Beta need UHF).
     * @param nSpinors Must be 1.
     * @return One nAO x nMOs matrix.
     */
    std::vector<ComplexMatrix> getMOCoefficients(const std::string &MOFile, size_t nMOs, int spin, size_t nSpinors = 1) const override;

    /**
     * @brief Read all orbitals of one spin from `<NAME>.orbs.res.h5` (SPIN::Paired) or `<NAME>.orbs.unres.h5` (SPIN::Alpha/Beta).
     * @param spin The spin of the orbitals; must match the Serenity SCF mode.
     * @return The nAO x nAO coefficient matrix with rows in MRChem's AO order (columns = MOs in ascending energy),
     *         and the nAO orbital energies.
     */
    std::pair<DoubleMatrix, DoubleVector> readCoefficients(int spin) const;

private:
    /** @brief Read settings, geometry and basis; aborts on missing files or unsupported content. */
    void readBasisFile() override final;

    /** @brief Read NAME, IDENTIFIER, CHARGE, SPIN, SCFMODE, LABEL, BASISLIBPATH, FIRSTECP, MAKESPHERICALBASIS from the `.settings` file. */
    void readSettings();

    /** @brief Read the nuclei from `<NAME>.xyz` (Angstrom) and check its ID. */
    void readGeometry();

    /** @brief Read the shells of all elements present from the Turbomole-format basis file; one AOBasis per nucleus. */
    void readTurbomoleBasis();

    /** @brief Path of the basis file: `<dir>/<LABEL>`, else `<BASISLIBPATH>/<LABEL>`. */
    std::filesystem::path findBasisFile() const;

    /** @brief Read the shells of one element block of the basis file; `ifs` is positioned after the block header. */
    std::vector<AOContraction> readElementShells(std::istream &ifs, const std::string &where) const;

    /** @brief Set up aoReordering from the basis. */
    void makeAOReordering();

    /** @brief Value of a key in the settings; aborts if missing or repeated. */
    std::string getSetting(const std::multimap<std::string, std::string> &settings, const std::string &key) const;

    /** @brief Integer value of a key in the settings; aborts if missing or not an integer. */
    int getIntSetting(const std::multimap<std::string, std::string> &settings, const std::string &key) const;

    /** @brief Lower-case copy of a string (element symbols and basis labels are case-insensitive). */
    std::string toLower(std::string s) const;

    std::filesystem::path dir; ///< Directory of the Serenity system files
    std::string name;          ///< System name (`NAME`), prefix of all files
    std::string identifier;    ///< System ID (`IDENTIFIER`), stored in every file of the system
    bool restricted = true;    ///< `SCFMODE` RESTRICTED or UNRESTRICTED
    int charge = 0;            ///< `CHARGE`
    int nUnpaired = 0;         ///< `SPIN` = N_alpha - N_beta
    std::string basisLabel;    ///< `LABEL` = file name of the basis
    std::string basisLibPath;  ///< `BASISLIBPATH`
    int firstECP = 0;          ///< `FIRSTECP`: ECPs are used for Z >= firstECP
    Eigen::PermutationMatrix<Eigen::Dynamic> aoReordering; ///< AO order Serenity -> MRChem: C_MRChem = aoReordering * C_Serenity
};

} // namespace gto_utils
} // namespace mrchem
