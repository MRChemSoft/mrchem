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

#include "utils/gto_utils/SerenityAOReader.h"

#include "chemistry/PeriodicTable.h"
#include "chemistry/PhysicalConstants.h"

#include <H5Cpp.h>
#include <MRCPP/Printer>

#include <cctype>
#include <fstream>
#include <regex>
#include <set>
#include <sstream>

namespace mrchem {
namespace gto_utils {

/**
 * @brief Read a two-dimensional double dataset of an HDF5 file (file-local, so the header needs no HDF5 include).
 * @param file The open HDF5 file.
 * @param name The name of the dataset in the root group.
 * @return The dataset as a matrix; Serenity (Eigen3-HDF5) stores matrices row-major with dims (rows, cols).
 */
static DoubleMatrix readMatrix(const H5::H5File &file, const std::string &name) {
    H5::DataSet ds = file.openDataSet(name);
    H5::DataSpace space = ds.getSpace();
    if (space.getSimpleExtentNdims() != 2) MSG_ABORT("Serenity file " << file.getFileName() << ": dataset " << name << " is not two-dimensional");
    hsize_t dims[2];
    space.getSimpleExtentDims(dims);
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> M(dims[0], dims[1]);
    ds.read(M.data(), H5::PredType::NATIVE_DOUBLE);
    return M;
}

SerenityAOReader::SerenityAOReader(const std::string &settingsFile) {
    if (not std::filesystem::is_regular_file(settingsFile)) MSG_ABORT("Failed to open Serenity settings file: " << settingsFile);
    this->AOFile = settingsFile;
    readBasisFile();
}

void SerenityAOReader::readBasisFile() {
    readSettings();
    std::filesystem::path basisH5 = this->dir / (this->name + ".basis.h5");
    if (std::filesystem::exists(basisH5)) MSG_ABORT("Serenity system " << this->AOFile << " has a truncated or extended basis (" << basisH5.string() << "), which is not supported");
    readGeometry();
    readTurbomoleBasis();
    makeAOReordering();
}

void SerenityAOReader::readSettings() {
    // Lines "KEY value" in blocks "+system ... -system", e.g. "NAME h2o" or "LABEL DEF2-SVP".
    // The keys read here occur only once in the file (checked in getSetting), so the blocks are not needed.
    std::multimap<std::string, std::string> settings;
    std::ifstream ifs(this->AOFile);
    std::string line;
    while (std::getline(ifs, line)) {
        std::istringstream iss(line);
        std::string key, value;
        if (iss >> key and std::getline(iss >> std::ws, value)) {
            value.erase(value.find_last_not_of(" \t\r") + 1); // trailing blanks
            settings.insert({key, value});
        }
    }

    this->name = getSetting(settings, "NAME");
    std::filesystem::path file(this->AOFile);
    if (file.filename() != this->name + ".settings") MSG_ABORT("Serenity settings file " << this->AOFile << ": file name must be <NAME>.settings, with NAME = " << this->name << " from the file");
    this->dir = file.parent_path();
    this->identifier = getSetting(settings, "IDENTIFIER");
    this->charge = getIntSetting(settings, "CHARGE");
    this->nUnpaired = getIntSetting(settings, "SPIN");
    if (this->nUnpaired < 0) MSG_ABORT("Serenity settings file " << this->AOFile << ": SPIN = N_alpha - N_beta = " << this->nUnpaired << " < 0 is not supported (MRChem needs N_alpha >= N_beta)");
    this->basisLabel = getSetting(settings, "LABEL");
    this->basisLibPath = getSetting(settings, "BASISLIBPATH");
    this->firstECP = getIntSetting(settings, "FIRSTECP");

    std::string scfMode = getSetting(settings, "SCFMODE");
    if (scfMode != "RESTRICTED" and scfMode != "UNRESTRICTED") MSG_ABORT("Serenity settings file " << this->AOFile << ": unknown SCFMODE " << scfMode);
    this->restricted = (scfMode == "RESTRICTED");

    std::string spherical = getSetting(settings, "MAKESPHERICALBASIS");
    if (spherical != "true" and spherical != "false") MSG_ABORT("Serenity settings file " << this->AOFile << ": MAKESPHERICALBASIS must be true or false, got " << spherical);
    this->cartesian = (spherical == "false");
}

void SerenityAOReader::readGeometry() {
    // Line 1: number of atoms, line 2: "ID: <identifier>", then one line "<symbol> <x> <y> <z>" (Angstrom) per atom
    std::filesystem::path file = this->dir / (this->name + ".xyz");
    std::ifstream ifs(file);
    if (not ifs) MSG_ABORT("Failed to open Serenity geometry file: " << file.string());

    // Header lines read as whole lines, so that anything after the ID on line 2 is ignored
    std::string line1, line2, idTag, id;
    std::getline(ifs, line1);
    std::getline(ifs, line2);
    int nAtoms = 0;
    if (not(std::istringstream(line1) >> nAtoms)) MSG_ABORT("Serenity geometry file " << file.string() << ": cannot read the number of atoms on line 1");
    std::istringstream(line2) >> idTag >> id;
    if (idTag != "ID:" or id != this->identifier) MSG_ABORT("Serenity geometry file " << file.string() << " belongs to another system: ID " << id << ", expected " << this->identifier);

    const double angToBohr = PhysicalConstants::get("angstrom2bohrs");
    PeriodicTable pt;
    for (int i = 0; i < nAtoms; i++) {
        std::string symbol;
        mrcpp::Coord<3> r;
        if (not(ifs >> symbol >> r[0] >> r[1] >> r[2])) MSG_ABORT("Serenity geometry file " << file.string() << ": cannot read atom " << i + 1 << " of " << nAtoms);
        if (symbol.back() == ':') MSG_ABORT("Serenity geometry file " << file.string() << ": ghost atom " << symbol << " is not supported");
        for (double &x : r) x *= angToBohr;
        this->nuclei.push_back(std::make_shared<Nucleus>(pt.getElement(symbol.c_str()), r));
    }
}

void SerenityAOReader::readTurbomoleBasis() {
    // Turbomole format, e.g.
    //   $basis
    //   *
    //   o   DEF2-SVP            <- block header: element and basis label
    //   *
    //       5  s                <- shell: number of primitives and shell type
    //    2266.1767785  -0.0053  <- one line "exponent coefficient" per primitive
    //   ...
    //   *                       <- end of the block
    //   $ecp                    <- ECP section, same block headers
    std::filesystem::path file = findBasisFile();
    std::ifstream ifs(file);

    std::set<std::string> elements; // elements of the molecule, lower case as in the basis file
    for (const auto &nuc : this->nuclei) elements.insert(toLower(nuc->getElement().getSymbol()));

    std::map<std::string, std::vector<AOContraction>> shells; // shells of each element
    std::set<std::string> elementsWithECP;
    std::string section, line;
    while (std::getline(ifs, line)) {
        std::istringstream iss(line);
        std::string word1, word2;
        if (not(iss >> word1)) continue; // empty line
        if (word1[0] == '$') {
            section = word1;
            continue;
        }
        // Block header "<element> <label>" of an element in the molecule
        std::string element = toLower(word1);
        if (not(iss >> word2) or elements.count(element) == 0) continue;
        if (section == "$ecp") elementsWithECP.insert(element);
        if (section == "$basis" and toLower(word2) == toLower(this->basisLabel) and shells.count(element) == 0)
            shells[element] = readElementShells(ifs, "Serenity basis file " + file.string() + ", element " + element);
    }

    for (const auto &nuc : this->nuclei) {
        std::string element = toLower(nuc->getElement().getSymbol());
        if (shells.count(element) == 0) MSG_ABORT("Serenity basis file " << file.string() << " has no " << this->basisLabel << " basis for element " << element);
        if (nuc->getElement().getZ() >= this->firstECP and elementsWithECP.count(element) > 0)
            MSG_ABORT("Serenity basis file " << file.string() << " has an ECP for element " << element << " (Z >= FIRSTECP = " << this->firstECP << "), which is not supported");
        AOBasis bas;
        for (const AOContraction &shell : shells[element]) bas.append(shell);
        this->basis.push_back(std::make_shared<AOBasis>(bas));
    }
}

std::filesystem::path SerenityAOReader::findBasisFile() const {
    std::filesystem::path local = this->dir / this->basisLabel;
    std::filesystem::path library = std::filesystem::path(this->basisLibPath) / this->basisLabel;
    if (std::filesystem::is_regular_file(local)) return local;
    if (std::filesystem::is_regular_file(library)) return library;
    MSG_ABORT("Serenity basis file " << this->basisLabel << " not found, looked for " << local.string() << " and " << library.string());
}

std::vector<AOContraction> SerenityAOReader::readElementShells(std::istream &ifs, const std::string &where) const {
    // "*" after the block header, possibly after comment lines
    std::string word, line;
    while (ifs >> word and word[0] == '#') std::getline(ifs, line);
    if (word != "*") MSG_ABORT(where << ": expected '*' after the block header, got '" << word << "'");

    // Block body up to the next "*"; Fortran exponents as in Serenity (1.0D-01 -> 1.0E-01)
    std::string body;
    while (std::getline(ifs, line) and line.find('*') == std::string::npos) body += line + "\n";
    std::istringstream bss(std::regex_replace(body, std::regex("D([+-])"), "E$1"));

    const std::string types = "spdfghikmno"; // shell type -> l = 0, 1, 2, ...
    std::vector<AOContraction> shells;
    int nPrim;
    while (bss >> nPrim) {
        std::string type;
        bss >> type;
        size_t l = (type.size() == 1) ? types.find(type) : std::string::npos;
        if (l == std::string::npos) MSG_ABORT(where << ": unknown shell type '" << type << "'");
        if (l > 6) MSG_ABORT(where << ": shell " << type << ", angular momentum > 6 not supported");
        if (nPrim < 1) MSG_ABORT(where << ": shell with " << nPrim << " primitives");

        AOContraction shell(static_cast<int>(l), true);
        for (int i = 0; i < nPrim; i++) {
            double exponent, coefficient;
            if (not(bss >> exponent >> coefficient)) MSG_ABORT(where << ": cannot read primitive " << i + 1 << " of " << nPrim << " of a " << type << " shell");
            shell.append(exponent, coefficient);
        }
        shells.push_back(shell);
    }
    if (not bss.eof()) MSG_ABORT(where << ": cannot read the shells");
    if (shells.empty()) MSG_ABORT(where << ": no shells");
    return shells;
}

void SerenityAOReader::makeAOReordering() {
    // Serenity (libint) and MRChem order the AOs the same way, except spherical p shells:
    // Serenity (y, z, x), MRChem (x, y, z). C_MRChem = aoReordering * C_Serenity.
    int nAO = 0;
    for (const auto &bas : this->basis) {
        for (size_t i = 0; i < bas->size(); i++) {
            int l = bas->getContraction(i).getMoment();
            nAO += this->cartesian ? (l + 1) * (l + 2) / 2 : 2 * l + 1;
        }
    }
    this->aoReordering.resize(nAO);
    this->aoReordering.setIdentity();
    if (this->cartesian) return;

    int first = 0; // first AO of the current shell
    for (const auto &bas : this->basis) {
        for (size_t i = 0; i < bas->size(); i++) {
            int l = bas->getContraction(i).getMoment();
            // Serenity row k goes to MRChem row indices(k): y -> 1, z -> 2, x -> 0
            if (l == 1) this->aoReordering.indices().segment(first, 3) << first + 1, first + 2, first + 0;
            first += 2 * l + 1;
        }
    }
}

std::string SerenityAOReader::getSetting(const std::multimap<std::string, std::string> &settings, const std::string &key) const {
    if (settings.count(key) != 1) MSG_ABORT("Serenity settings file " << this->AOFile << ": " << key << " found " << settings.count(key) << " times, expected once");
    auto it = settings.find(key);
    return it->second;
}

int SerenityAOReader::getIntSetting(const std::multimap<std::string, std::string> &settings, const std::string &key) const {
    std::string value = getSetting(settings, key);
    std::istringstream iss(value);
    int n = 0;
    if (not(iss >> n) or not iss.eof()) MSG_ABORT("Serenity settings file " << this->AOFile << ": " << key << " " << value << " is not an integer");
    return n;
}

std::string SerenityAOReader::toLower(std::string s) const {
    for (char &c : s) c = std::tolower(static_cast<unsigned char>(c));
    return s;
}

std::pair<DoubleMatrix, DoubleVector> SerenityAOReader::readCoefficients(int spin) const {
    bool paired = (spin == SPIN::Paired);
    if (paired and not this->restricted)
        MSG_ABORT("Serenity system " << this->AOFile << " is unrestricted (SPIN = N_alpha - N_beta = " << this->nUnpaired
                                     << "), but the MRChem input is restricted: use restricted = false and multiplicity = SPIN + 1");
    if (not paired and this->restricted) MSG_ABORT("Serenity system " << this->AOFile << " is restricted, but the MRChem input is unrestricted: use restricted = true");

    std::string mode = paired ? "res" : "unres";
    std::filesystem::path file = this->dir / (this->name + ".orbs." + mode + ".h5");
    if (not std::filesystem::is_regular_file(file)) {
        std::filesystem::path tmpFile = this->dir / ("tmp.orbs." + mode + ".h5"); // Serenity writes only this if its SCF did not converge
        if (std::filesystem::exists(tmpFile)) MSG_ABORT("Serenity orbital file " << file.string() << " not found, but " << tmpFile.string() << " exists: the Serenity SCF did not converge");
        MSG_ABORT("Serenity orbital file " << file.string() << " not found");
    }

    std::string suffix = paired ? "" : (spin == SPIN::Alpha) ? "_alpha" : "_beta";
    std::string id;
    DoubleMatrix C, eps;
    try {
        H5::Exception::dontPrint();
        H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        H5::Attribute attr = h5.openAttribute("ID");
        attr.read(attr.getStrType(), id);
        C = readMatrix(h5, "coefficients" + suffix);  // C(AO, MO)
        eps = readMatrix(h5, "eigenvalues" + suffix); // (nAO, 1)
    } catch (const H5::Exception &e) { MSG_ABORT("Error reading Serenity orbital file " << file.string() << ": " << e.getDetailMsg()); }

    if (id != this->identifier) MSG_ABORT("Serenity orbital file " << file.string() << " belongs to another system: ID " << id << ", expected " << this->identifier);
    int nAO = this->aoReordering.size();
    if (C.rows() != nAO or C.cols() != nAO or eps.rows() != nAO or eps.cols() != 1)
        MSG_ABORT("Serenity orbital file " << file.string() << ": " << C.rows() << " x " << C.cols() << " coefficients and " << eps.rows() << " x " << eps.cols() << " eigenvalues, expected " << nAO
                                           << " AOs from the basis file " << this->basisLabel);
    return {this->aoReordering * C, eps.col(0)};
}

std::vector<ComplexMatrix> SerenityAOReader::getMOCoefficients(const std::string &MOFile, size_t nMOs, int spin, size_t nSpinors) const {
    if (nSpinors != 1) MSG_ABORT("Serenity MO coefficients need nSpinors = 1, got " << nSpinors);
    auto [C, eps] = readCoefficients(spin); // first: an SCF-mode mismatch must abort with its own message, not with the electron-count one

    // The first nMOs orbitals (lowest energies) are taken, so nMOs must be the number of electrons of this spin in Serenity
    int nElectrons = -this->charge;
    for (const auto &nuc : this->nuclei) nElectrons += nuc->getElement().getZ();
    int nExpected = nElectrons / 2;
    if (spin == SPIN::Alpha) nExpected = (nElectrons + this->nUnpaired) / 2;
    if (spin == SPIN::Beta) nExpected = (nElectrons - this->nUnpaired) / 2;
    if (static_cast<int>(nMOs) != nExpected)
        MSG_ABORT("MRChem asks for " << nMOs << " orbitals, but Serenity system " << this->AOFile << " has " << nExpected << " (" << nElectrons << " electrons with CHARGE = " << this->charge
                                     << ", SPIN = N_alpha - N_beta = " << this->nUnpaired << "): use the same charge in MRChem and multiplicity = SPIN + 1");

    if (static_cast<int>(nMOs) > C.cols()) MSG_ABORT("MRChem asks for " << nMOs << " orbitals, but Serenity system " << this->AOFile << " has only " << C.cols());
    if (not eps.head(nMOs).allFinite()) MSG_ABORT("Serenity system " << this->AOFile << ": one of the " << nMOs << " lowest orbital energies is not finite (orbital removed for linear dependency)");
    return {C.leftCols(nMOs).cast<ComplexDouble>()};
}

} // namespace gto_utils
} // namespace mrchem
