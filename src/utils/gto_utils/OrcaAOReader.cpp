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

#include "utils/gto_utils/OrcaAOReader.h"

#include "chemistry/PeriodicTable.h"
#include "chemistry/PhysicalConstants.h"

#include <MRCPP/Printer>

#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>

using nlohmann::json;

namespace mrchem {
namespace gto_utils {

OrcaAOReader::OrcaAOReader(const std::string &basisFile) {
    if (not std::filesystem::is_regular_file(basisFile)) MSG_ABORT("Failed to open ORCA JSON file: " << basisFile);
    this->AOFile = basisFile;
    readBasisFile();
}

void OrcaAOReader::readBasisFile() try {
    std::ifstream ifs(this->AOFile);
    const json mol = json::parse(ifs).at("Molecule");

    const std::string units = mol.at("CoordinateUnits");
    if (units != "Bohrs" and units != "Angs") MSG_ABORT("Unknown CoordinateUnits '" << units << "' in ORCA JSON file " << this->AOFile);
    const double toBohr = (units == "Angs") ? PhysicalConstants::get("angstrom2bohrs") : 1.0;

    // Nuclei, basis, and the map from OrbitalExp AO index to (ORCA AO index, sign)
    // ORCA's AO names within a shell, in ORCA order (as in OrbitalLabels)
    const std::vector<std::vector<std::string>> aoNames = {
        {"s"}, {"pz", "px", "py"}, {"dz2", "dxz", "dyz", "dx2y2", "dxy"}, {"f0", "f+1", "f-1", "f+2", "f-2", "f+3", "f-3"}, {"g0", "g+1", "g-1", "g+2", "g-2", "g+3", "g-3", "g+4", "g-4"}};
    const std::string lLetters = "spdfg";
    std::vector<int> aoMap;
    std::vector<double> aoSign;
    std::vector<std::string> orcaNames; // expected name of each ORCA AO, to check OrbitalLabels
    PeriodicTable pt;
    for (const auto &atom : mol.at("Atoms")) {
        const Element &element = pt.getElement(atom.at("ElementNumber").get<int>());
        std::vector<double> r = atom.at("Coords");
        mrcpp::Coord<3> coord{r[0] * toBohr, r[1] * toBohr, r[2] * toBohr};
        this->nuclei.push_back(std::make_shared<Nucleus>(element, coord));

        AOBasis bas;
        for (const auto &shell : atom.at("Basis")) {
            const std::string name = shell.at("Shell");
            const size_t l = lLetters.find(name);
            if (name.size() != 1 or l == std::string::npos) MSG_ABORT("Unsupported shell '" << name << "' in ORCA JSON file " << this->AOFile << " (only s, p, d, f, g)");
            std::vector<double> expo = shell.at("Exponents");
            std::vector<double> coef = shell.at("Coefficients");
            AOContraction ctr(static_cast<int>(l));
            for (size_t k = 0; k < expo.size(); k++) ctr.append(expo[k], coef[k]);
            bas.append(ctr);

            // ORCA order in a shell: m = 0, +1, -1, +2, -2, ... (p: z, x, y); OrbitalExp: m = -l..l (p: x, y, z)
            const int offset = static_cast<int>(orcaNames.size());
            for (int m = -static_cast<int>(l); m <= static_cast<int>(l); m++) {
                int pos = (l == 1) ? (m + 2) % 3 : ((m > 0) ? 2 * m - 1 : -2 * m); // p: x, y, z <- ORCA 1, 2, 0
                aoMap.push_back(offset + pos);
                aoSign.push_back((std::abs(m) == 3 or std::abs(m) == 4) ? -1.0 : 1.0);
            }
            orcaNames.insert(orcaNames.end(), aoNames[l].begin(), aoNames[l].end());
        }
        this->basis.push_back(std::make_shared<AOBasis>(bas));
    }
    const int nAO = static_cast<int>(aoMap.size());

    // Consistency of the basis with the MO coefficients
    const json &mos = mol.at("MolecularOrbitals").at("MOs");
    if (mos.empty() or mos[0].at("MOCoefficients").size() != aoMap.size())
        MSG_ABORT("ORCA JSON file " << this->AOFile << ": basis has " << nAO << " spherical AOs, but the MOs have " << (mos.empty() ? 0 : mos[0].at("MOCoefficients").size()) << " coefficients");
    if (mol.at("MolecularOrbitals").contains("OrbitalLabels")) {
        const std::vector<std::string> labels = mol.at("MolecularOrbitals").at("OrbitalLabels"); // nAO (RHF) or 2 nAO (UHF) entries
        if (labels.size() < aoMap.size()) MSG_ABORT("ORCA JSON file " << this->AOFile << ": " << labels.size() << " OrbitalLabels for " << nAO << " AOs");
        for (int i = 0; i < nAO; i++) {
            std::string lab = labels[i].substr(labels[i].find_last_of(' ') + 1); // e.g. "2px"
            size_t k = lab.find_first_not_of("0123456789");
            if (k == std::string::npos or lab.substr(k) != orcaNames[i])
                MSG_ABORT("ORCA JSON file " << this->AOFile << ": OrbitalLabels[" << i << "] = '" << labels[i] << "' does not match the basis");
        }
    }

    // Occupied MOs per spin block
    const std::string hfTyp = mol.at("HFTyp");
    if (hfTyp != "RHF" and hfTyp != "UHF") MSG_ABORT("ORCA JSON file " << this->AOFile << ": HFTyp " << hfTyp << " is not supported (only RHF and UHF)");
    this->restricted = (hfTyp == "RHF");
    const size_t nBlocks = this->restricted ? 1 : 2;
    if (mos.size() % nBlocks != 0) MSG_ABORT("ORCA JSON file " << this->AOFile << ": odd number of MOs (" << mos.size() << ") for UHF");
    const size_t blockSize = mos.size() / nBlocks;
    for (size_t b = 0; b < nBlocks; b++) {
        std::vector<size_t> occ;
        for (size_t i = b * blockSize; i < (b + 1) * blockSize; i++)
            if (mos[i].at("Occupancy").get<double>() > 0.0) occ.push_back(i);
        DoubleMatrix C(nAO, occ.size());
        for (size_t j = 0; j < occ.size(); j++) {
            const std::vector<double> c = mos[occ[j]].at("MOCoefficients");
            for (int a = 0; a < nAO; a++) C(a, j) = aoSign[a] * c[aoMap[a]];
        }
        this->occMOs.push_back(C);
    }
} catch (const json::exception &e) { MSG_ABORT("Error reading ORCA JSON file " << this->AOFile << ": " << e.what()); }

std::vector<ComplexMatrix> OrcaAOReader::getMOCoefficients(const std::string &MOFile, size_t nMOs, int spin, size_t nSpinors) const {
    if (nSpinors != 1) MSG_ABORT("ORCA JSON files hold one-component orbitals, got nSpinors = " << nSpinors);
    if ((spin == SPIN::Paired) != this->restricted)
        MSG_ABORT("ORCA JSON file " << this->AOFile << " is " << (this->restricted ? "RHF" : "UHF") << ", but MRChem needs " << (this->restricted ? "unrestricted" : "restricted") << " orbitals");
    const DoubleMatrix &C = this->occMOs[(spin == SPIN::Beta) ? 1 : 0];
    if (static_cast<size_t>(C.cols()) != nMOs)
        MSG_ABORT("ORCA JSON file " << this->AOFile << " has " << C.cols() << " occupied orbitals of this spin, but MRChem needs " << nMOs
                                    << ". Check charge and multiplicity; with pseudopotentials, the ORCA ECP must replace as many core electrons as the MRChem pseudopotential.");
    return {C.cast<ComplexDouble>()};
}

} // namespace gto_utils
} // namespace mrchem
