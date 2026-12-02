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

#include <set>
#include <MRCPP/Printer>

#include "XCFun.h"

namespace mrdft {

void XCFun::setFunctional(const std::string &name, double c) {
    functional_specs.emplace_back(name, c);
    if (xcfun_set(xcfun.get(), name.c_str(), c) != 0) MSG_ABORT("XCFun: could not set functional '" << name << "'");
}

void XCFun::initFunctionalLibrary(bool &lda, bool &gga, bool &mgga, int order, bool gamma) {
    gga = xcfun_is_gga(xcfun.get());
    mgga = xcfun_is_metagga(xcfun.get());
    lda = not(gga or mgga);
    unsigned int mode = 1;                             //!< only partial derivative mode implemented
    unsigned int func_type = mgga ? 2 : (gga ? 1 : 0); //!< LDA = 0, GGA = 1, meta-GGA = 2
    unsigned int dens_type = 1 + spin;                 //!< only n (dens_type = 1) or alpha & beta (denst_type = 2) supported now.
    unsigned int laplacian = 0;                        //!< no laplacian
    unsigned int kinetic = mgga ? 1 : 0;               //!< kinetic energy density (tau) for meta-GGAs
    unsigned int current = 0;                          //!< no current density
    unsigned int exp_derivative = not(gamma);          //!< use gamma or explicit derivatives
    if (lda) exp_derivative = 0;                       //!< fall back to gamma-type derivatives if LDA
    int ierr = xcfun_user_eval_setup(xcfun.get(), order, func_type, dens_type, mode, laplacian, kinetic, current, exp_derivative);
    if (ierr != 0) MSG_ABORT("XCFun: eval setup failed (code " + std::to_string(ierr) + "): the functional needs an input MRChem does not provide (e.g. the Laplacian) or the derivative order is invalid\n");
}

double XCFun::getAmountExx() const {
    double exx = 0;
    xcfun_get(xcfun.get(), "exx", &exx);
    return exx;
}

void XCFun::printFunctionalReference(int out_txt_width) const {
    // Print header and provide wrapping utility via XClib helpers
    XCLib::printReferenceHeader();
    printout(0, xcfun_splash());
    printout(0, "\nXCFun functionals used in this calculation:\n");
    std::set<std::string> printed_names;
    for (const auto &spec : functional_specs) {
        const std::string &func_name = spec.first;
        if (!printed_names.insert(func_name).second) continue;
        std::string xcfun_ref = xcfun_describe_long(func_name.c_str());
        std::string xcfun_ref_str = "  - " + xcfun_ref;
        XCLib::printWrap(xcfun_ref_str, out_txt_width, 4);
    }
    return;
}

void XCFun::callLibEval(const Eigen::MatrixXd &inp, Eigen::MatrixXd &out) const {
    const size_t nPts = inp.cols();
    for (size_t i = 0; i < nPts; i++) {
        if (spin) {
            if (inp(0, i) < cutoff and inp(1, i) < cutoff) continue;
        } else {
            if (inp(0, i) < cutoff) continue;
        }
        xcfun_eval(xcfun.get(), inp.col(i).data(), out.col(i).data());
    }
}

} // namespace mrdft
