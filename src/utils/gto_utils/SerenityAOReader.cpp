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

#include <MRCPP/Printer>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace mrchem {
namespace gto_utils {

/** @brief Lower-case copy of a string */
static std::string toLower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

/** @brief Integer value of a whole token; aborts naming the file otherwise */
static int toInt(const std::string &s, const std::filesystem::path &file) {
    size_t pos = 0;
    int v = 0;
    try {
        v = std::stoi(s, &pos);
    } catch (const std::exception &) { pos = 0; }
    if (pos == 0 or pos != s.size()) MSG_ABORT("Serenity file " << file.string() << ": '" << s << "' is not an integer");
    return v;
}

/** @brief Floating point value of a whole token, Fortran exponents (1.0D-01) allowed; aborts naming the file otherwise */
static double toDouble(std::string s, const std::filesystem::path &file) {
    std::replace(s.begin(), s.end(), 'D', 'E');
    std::replace(s.begin(), s.end(), 'd', 'E');
    size_t pos = 0;
    double v = 0.0;
    try {
        v = std::stod(s, &pos);
    } catch (const std::exception &) { pos = 0; }
    if (pos == 0 or pos != s.size()) MSG_ABORT("Serenity file " << file.string() << ": '" << s << "' is not a number");
    return v;
}

/**
 * @brief Shells of one element block of a Turbomole-format basis file.
 * @param ifs Stream positioned after the block header "<elem> <label>".
 * @return One contraction per shell, in file order. Aborts on format errors, on shells beyond i (l > 6) and on empty blocks.
 */
static std::vector<AOContraction> readElementShells(std::istream &ifs, const std::filesystem::path &file, const std::string &element) {
    const std::string where = "Serenity basis file " + file.string() + ", element " + element;
    // "*" after the header, possibly after comment lines (as in Turbomole's own files)
    std::string line, word;
    while (std::getline(ifs, line) and (std::istringstream(line) >> word) and word[0] == '#') word.clear();
    if (word.empty() or word[0] != '*') MSG_ABORT(where << ": expected '*' after the block header, got '" << line << "'");

    // Shells "<nPrim> <type>" with nPrim lines "<exponent> <coefficient>", up to the next "*"
    std::string body;
    while (std::getline(ifs, line) and line.find('*') == std::string::npos) body += line + "\n";
    std::istringstream bss(body);
    std::vector<AOContraction> shells;
    std::string nPrim, type;
    while (bss >> nPrim) {
        const int n = toInt(nPrim, file);
        if (n < 1) MSG_ABORT(where << ": shell with " << n << " primitives");
        if (not(bss >> type)) MSG_ABORT(where << ": shell type missing after " << nPrim);
        const size_t l = (type.size() == 1) ? std::string("spdfghikmno").find(toLower(type)) : std::string::npos;
        if (l == std::string::npos) MSG_ABORT(where << ": unknown shell type " << type);
        if (l > 6) MSG_ABORT(where << ": shell " << type << ", angular momentum > 6 not supported");
        AOContraction ctr(static_cast<int>(l), true);
        for (int k = 0; k < n; k++) {
            std::string e, c;
            if (not(bss >> e >> c)) MSG_ABORT(where << ": fewer than " << n << " primitives in a " << type << " shell");
            ctr.append(toDouble(e, file), toDouble(c, file));
        }
        shells.push_back(ctr);
    }
    if (shells.empty()) MSG_ABORT(where << ": no shells");
    return shells;
}

SerenityAOReader::SerenityAOReader(const std::string &settingsFile) {
    if (not std::filesystem::is_regular_file(settingsFile)) MSG_ABORT("Failed to open Serenity settings file: " << settingsFile);
    this->AOFile = settingsFile;
    readBasisFile();
}

void SerenityAOReader::readBasisFile() {
    readSettings();
    const std::filesystem::path basisH5 = this->dir / (this->name + ".basis.h5");
    if (std::filesystem::exists(basisH5)) MSG_ABORT("Serenity system " << this->AOFile << " has a truncated or extended basis (" << basisH5.string() << "), which is not supported");
    readGeometry();
    readTurbomoleBasis();
}

void SerenityAOReader::readSettings() {
    const std::filesystem::path file(this->AOFile);
    std::ifstream ifs(file);
    if (not ifs) MSG_ABORT("Failed to open Serenity settings file: " << file.string());

    // key -> value of the +system and +basis blocks (nested blocks such as +dft inside +system are skipped)
    std::map<std::string, std::string> sys, bas;
    std::vector<std::string> blocks;
    std::string line;
    while (std::getline(ifs, line)) {
        std::istringstream iss(line);
        std::string key;
        if (not(iss >> key) or key[0] == '#') continue;
        if (key[0] == '+') {
            blocks.push_back(toLower(key.substr(1)));
        } else if (key[0] == '-') {
            if (not blocks.empty()) blocks.pop_back();
        } else if (not blocks.empty() and (blocks.back() == "system" or blocks.back() == "basis")) {
            std::string value;
            std::getline(iss >> std::ws, value);
            value.erase(value.find_last_not_of(" \t\r") + 1);
            ((blocks.back() == "system") ? sys : bas)[key] = value;
        }
    }
    auto get = [&file](const std::map<std::string, std::string> &m, const std::string &block, const std::string &key) -> const std::string & {
        auto it = m.find(key);
        if (it == m.end() or it->second.empty()) MSG_ABORT("Serenity settings file " << file.string() << ": no " << key << " in the +" << block << " block");
        return it->second;
    };

    this->name = get(sys, "system", "NAME");
    if (file.extension() != ".settings" or file.stem() != this->name)
        MSG_ABORT("Serenity settings file " << file.string() << ": file name must be <NAME>.settings, with NAME = " << this->name << " from the file");
    this->dir = file.parent_path();
    this->identifier = get(sys, "system", "IDENTIFIER");
    this->charge = toInt(get(sys, "system", "CHARGE"), file);
    this->spin = toInt(get(sys, "system", "SPIN"), file);
    const std::string scfMode = toLower(get(sys, "system", "SCFMODE"));
    if (scfMode != "restricted" and scfMode != "unrestricted") MSG_ABORT("Serenity settings file " << file.string() << ": unknown SCFMODE " << scfMode);
    this->restricted = (scfMode == "restricted");

    this->basisLabel = get(bas, "basis", "LABEL");
    this->basisLibPath = get(bas, "basis", "BASISLIBPATH");
    this->firstECP = toInt(get(bas, "basis", "FIRSTECP"), file);
    const std::string spherical = toLower(get(bas, "basis", "MAKESPHERICALBASIS"));
    if (spherical != "true" and spherical != "false") MSG_ABORT("Serenity settings file " << file.string() << ": MAKESPHERICALBASIS must be true or false, got " << spherical);
    this->cartesian = (spherical == "false");
}

void SerenityAOReader::readGeometry() {
    const std::filesystem::path file = this->dir / (this->name + ".xyz");
    std::ifstream ifs(file);
    if (not ifs) MSG_ABORT("Failed to open Serenity geometry file: " << file.string());

    std::string line, word, id;
    std::getline(ifs, line);
    std::istringstream(line) >> word;
    const int nAtoms = toInt(word, file);
    std::getline(ifs, line);
    std::istringstream(line) >> word >> id;
    if (word != "ID:" or id != this->identifier)
        MSG_ABORT("Serenity geometry file " << file.string() << " belongs to another system: line 2 is '" << line << "', expected 'ID: " << this->identifier << "'");

    const double angToBohr = PhysicalConstants::get("angstrom2bohrs");
    PeriodicTable pt;
    for (int i = 0; i < nAtoms; i++) {
        std::string symbol, x, y, z;
        if (not std::getline(ifs, line) or not(std::istringstream(line) >> symbol >> x >> y >> z))
            MSG_ABORT("Serenity geometry file " << file.string() << ": expected " << nAtoms << " atoms, found " << i);
        if (symbol.back() == ':') MSG_ABORT("Serenity geometry file " << file.string() << ": ghost atom " << symbol << " is not supported");
        const Element &element = pt.getElement(symbol.c_str());
        mrcpp::Coord<3> coord{toDouble(x, file) * angToBohr, toDouble(y, file) * angToBohr, toDouble(z, file) * angToBohr};
        this->nuclei.push_back(std::make_shared<Nucleus>(element, coord));
    }
}

void SerenityAOReader::readTurbomoleBasis() {
    // Same lookup as Serenity's BASISLIBPATH, but a copy next to the .settings file comes first
    std::vector<std::filesystem::path> candidates{this->dir / this->basisLabel, std::filesystem::path(this->basisLibPath) / this->basisLabel};
    std::filesystem::path file;
    for (const auto &c : candidates) {
        if (std::filesystem::is_regular_file(c)) {
            file = c;
            break;
        }
    }
    if (file.empty()) MSG_ABORT("Serenity basis file " << this->basisLabel << " not found, looked for " << candidates[0].string() << " and " << candidates[1].string());
    std::ifstream ifs(file);
    if (not ifs) MSG_ABORT("Failed to open Serenity basis file: " << file.string());

    std::set<std::string> elements; // lower-case symbols of the elements present
    for (const auto &nuc : this->nuclei) elements.insert(toLower(nuc->getElement().getSymbol()));

    // Turbomole format: "$basis" section with blocks "<elem> <label>", "*", shells "<nPrim> <l>" + nPrim lines
    // "<exponent> <coefficient>", "*"; "$ecp" section with blocks "<elem> <label>" for the ECPs
    const std::string label = toLower(this->basisLabel);
    std::map<std::string, std::vector<AOContraction>> shells; // per element, in file order
    std::set<std::string> withECP;
    std::string section, line;
    while (std::getline(ifs, line)) {
        std::istringstream iss(line);
        std::string w0, w1;
        if (not(iss >> w0) or w0[0] == '#') continue;
        if (w0[0] == '$') {
            section = toLower(w0);
            continue;
        }
        w0 = toLower(w0);
        if (not(iss >> w1) or elements.count(w0) == 0) continue;
        if (section == "$ecp") {
            withECP.insert(w0);
            continue;
        }
        if (section != "$basis" or toLower(w1) != label or shells.count(w0) > 0) continue;

        shells[w0] = readElementShells(ifs, file, w0);
    }

    for (const auto &nuc : this->nuclei) {
        const std::string el = toLower(nuc->getElement().getSymbol());
        if (shells.count(el) == 0) MSG_ABORT("Serenity basis file " << file.string() << " has no " << this->basisLabel << " basis for element " << el);
        if (nuc->getElement().getZ() >= this->firstECP and withECP.count(el) > 0)
            MSG_ABORT("Serenity basis file " << file.string() << " has an ECP for element " << el << " (Z >= FIRSTECP = " << this->firstECP << "), which is not supported");
    }

    // One AOBasis per nucleus. MRChem AO order equals Serenity's (libint) order, except spherical p: Serenity (y, z, x), MRChem (x, y, z)
    for (const auto &nuc : this->nuclei) {
        AOBasis bas;
        for (const AOContraction &ctr : shells[toLower(nuc->getElement().getSymbol())]) {
            bas.append(ctr);
            const int l = ctr.getMoment();
            const int nComp = this->cartesian ? (l + 1) * (l + 2) / 2 : 2 * l + 1;
            const int offset = static_cast<int>(this->aoMap.size());
            for (int k = 0; k < nComp; k++) {
                const int pos = (l == 1 and not this->cartesian) ? (k + 2) % 3 : k; // p: x, y, z <- Serenity 2, 0, 1
                this->aoMap.push_back(offset + pos);
                this->aoSign.push_back(1.0);
            }
        }
        this->basis.push_back(std::make_shared<AOBasis>(bas));
    }
}

std::vector<ComplexMatrix> SerenityAOReader::getMOCoefficients(const std::string &MOFile, size_t nMOs, int spin, size_t nSpinors) const {
    MSG_ABORT("Serenity MO coefficients: not implemented yet (system " << this->AOFile << ", " << this->aoMap.size() << " AOs)");
}

} // namespace gto_utils
} // namespace mrchem
