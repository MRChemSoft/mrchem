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

#include <MRCPP/Printer>
#include <MRCPP/Timer>

#include "XCPotential.h"
#include "qmfunctions/density_utils.h"
#include "qmoperators/one_electron/NablaOperator.h"
#include "qmfunctions/orbital_utils.h"
#include <vector>

using mrcpp::FunctionTree;
using mrcpp::Printer;
using mrcpp::Timer;

using QMOperator_p = std::shared_ptr<mrchem::QMOperator>;

namespace mrchem {

/** @brief Prepare the operator for application
 *
 * @param[in] prec Apply precision
 *
 * Sequence of steps required to compute the XC potentials:
 *
 * 1) Compute density
 * 2) Setup xcfun input functions (gradients etc.)
 * 3) Evaluate xcfun
 * 4) Compute XC energy by integrating energy density
 * 5) Compute XC potential(s) from xcfun output functions
 *
 */
void XCPotential::setup(double prec) {
    if (isSetup(prec)) return;
    setApplyPrec(prec);
    Timer timer;
    auto plevel = Printer::getPrintLevel();
    mrcpp::print::header(3, "Building XC operator");
    mrcpp::print::value(3, "Precision", prec, "(rel)", 5);
    mrcpp::print::separator(3, '-');
    if (this->mrdft == nullptr) MSG_ERROR("XCFunctional not initialized");
    if (this->potentials.size() != 0) MSG_ERROR("Potential not properly cleared");

    // Reset the XC grid: otherwise it is the union of the input grids of ALL earlier SCF iterations.
    // Meta-GGA only, so LDA/GGA results (and their test references) are unchanged.
    if (this->mrdft->functional().isMetaGGA()) this->mrdft->grid().clear();
    auto &grid = this->mrdft->grid().get();
    mrcpp::FunctionTreeVector<3> xc_inp = setupDensities(prec, grid);

    if (this->nucs != nullptr) { // Check if there are any NLCCs
        bool pairedDensity = !this->mrdft->functional().isSpin();
        std::vector<mrcpp::Coord<3>> nlccCoords;
        std::vector<double> prefacts;
        std::vector<double> nlccrs;
        // Eigen::VectorXd nlccqcores;
        for (size_t i = 0; i < this->nucs->size(); i++) {
            Nucleus nuc = (*nucs)[i];
            if ( nuc.hasPseudopotential()) {
                if (nuc.getPseudopotentialData()->getHasNlcc()) {
                    nlccCoords.push_back(nuc.getCoord());
                    double prefact = - nuc.getPseudopotentialData()->getQnlcc()
                        * (nuc.getPseudopotentialData()->getZeff() - nuc.getPseudopotentialData()->getZion())
                        / std::pow((std::sqrt(2 * M_PI) * nuc.getPseudopotentialData()->getRnlcc()), 3.0);
                    prefacts.push_back(prefact); // minus because rho is electron density not charge density
                    nlccrs.push_back(nuc.getPseudopotentialData()->getRnlcc());
                }
            }
        }
        bool hasnlcc = prefacts.size() > 0;
        if (hasnlcc) {
            auto rho_analytic = [prefacts, nlccCoords, nlccrs](const mrcpp::Coord<3> &r) {
                size_t n = prefacts.size();
                double rho = 0.0;
                for (size_t i = 0; i < n; i++) {
                    double rr = std::sqrt((r[0] - nlccCoords[i][0]) * (r[0] - nlccCoords[i][0])
                        + (r[1] - nlccCoords[i][1]) * (r[1] - nlccCoords[i][1])
                        + (r[2] - nlccCoords[i][2]) * (r[2] - nlccCoords[i][2]));
                    rho += prefacts[i] * std::exp(-rr * rr / (2 * nlccrs[i] * nlccrs[i]));
                }
                return rho;
            };
            double sigma = 0.6;
            auto gauss = [sigma, nlccCoords](const mrcpp::Coord<3> &r) {
                int n = nlccCoords.size();
                double rho = 0.0;
                for (int i = 0; i < n; i++) {
                    double rr = std::sqrt((r[0] - nlccCoords[i][0]) * (r[0] - nlccCoords[i][0])
                        + (r[1] - nlccCoords[i][1]) * (r[1] - nlccCoords[i][1])
                        + (r[2] - nlccCoords[i][2]) * (r[2] - nlccCoords[i][2]));
                    rho += std::exp(-rr * rr / (2 * sigma * sigma));
                }
                double gaussNormalization = 1.0 / (std::pow(2 * M_PI, 1.5) * std::pow(sigma, 3.0));
                return rho * gaussNormalization;
            };
            mrcpp::AnalyticFunction<3> rho_analytic_func(rho_analytic);
            mrcpp::CompFunction rho_nlcc;
            mrcpp::project(rho_nlcc, static_cast<std::function<double(const mrcpp::Coord<3>&)>>(gauss), prec);
            mrcpp::project(rho_nlcc, rho_analytic_func, prec);

            if (pairedDensity) {
                mrcpp::get_func(xc_inp, 0).add(1.0, rho_nlcc.real());
            } else {
                mrcpp::get_func(xc_inp, 0).add(0.5, rho_nlcc.real());
                mrcpp::get_func(xc_inp, 1).add(0.5, rho_nlcc.real());
            }
        }
    }

    mrcpp::FunctionTreeVector<3> xc_out = this->mrdft->evaluate(xc_inp, prec);

    // Fetch energy
    this->energy = this->mrdft->functional().XCenergy;

    // Fetch potential
    auto &v_local = mrcpp::get_func(xc_out, 1);
    auto *v_global = new mrcpp::FunctionTree<3>(v_local.getMRA());
    mrcpp::copy_grid(*v_global, v_local);
    mrcpp::copy_func(*v_global, v_local);
    this->potentials.push_back(std::make_tuple(1.0, v_global));

    if (this->mrdft->functional().isMetaGGA()) {
        // xc_out: f, v_xc per channel, v_tau per channel (restricted: v_tau in [2]; polarized: v_tau_a, v_tau_b in [3], [4])
        const int nCh = this->mrdft->functional().isSpin() ? 2 : 1;
        for (int s = 0; s < nCh; s++) {
            auto &v_tau = mrcpp::get_func(xc_out, 1 + nCh + s);
            auto tau_op = std::make_shared<QMPotential>(1, false); // adap is not used: union grid, see below
            tau_op->alloc(1);                                      // real() is only valid after alloc
            // v_tau * d_d phi on union(grid of d_d phi, grid of v_tau), without adaptive refinement. v_tau has a ridge
            // (only C0, at the edge of the smooth tau cutoff) near the H2 bond midpoint: refining the product to prec added
            // about one level per application and the grids grew every SCF cycle (H2 TPSS 1e-6 ran out of memory). On the
            // input grid alone (no union) the projection error of v_tau gives a residual floor ~5e-5.
            tau_op->setUnionGrid(true);
            mrcpp::copy_grid(tau_op->real(), v_tau);
            mrcpp::copy_func(tau_op->real(), v_tau);
            this->tauPotential[s] = tau_op;

            // Generalized Kohn-Sham operator for the tau dependence:
            //   dE_xc/dphi_i^* = -1/2 div( v_tau grad phi_i )   (v_tau_s for an orbital of spin s)
            // NB: A * B applies B first, so the product reads d_d(v_tau (d_d phi)).
            NablaOperator nabla(this->mrdft->functional().getTauDerivOp());
            RankZeroOperator &V_tau = this->tauPotential[s];
            this->tauOperator[s] = -0.5 * (nabla[0] * V_tau * nabla[0] + nabla[1] * V_tau * nabla[1] + nabla[2] * V_tau * nabla[2]);
            this->tauOperator[s].name() = "V_xc_tau";
            this->tauOperator[s].setup(prec);
        }
    }

    // Fetch potential
    if (this->mrdft->functional().isSpin()) {
        auto &v_local = mrcpp::get_func(xc_out, 2);
        auto *v_global = new mrcpp::FunctionTree<3>(v_local.getMRA());
        mrcpp::copy_grid(*v_global, v_local);
        mrcpp::copy_func(*v_global, v_local);
        this->potentials.push_back(std::make_tuple(1.0, v_global));
    }

    if (plevel == 2) {
        int totNodes = 0;
        int totSize = 0;
        for (size_t i = 0; i < this->potentials.size(); i++) {
            auto &f_i = mrcpp::get_func(this->potentials, i);
            totNodes += f_i.getNNodes();
            totSize += f_i.getSizeNodes();
        }
        auto t = timer.elapsed();
        mrcpp::print::tree(2, "XC operator", totNodes, totSize, t);
        if (this->mrdft->functional().isMetaGGA()) {
            for (int s = 0; s < 2; s++) {
                if (this->tauPotential[s].size() == 0) continue;
                auto &v_tau = mrcpp::get_func(xc_out, 1 + (this->mrdft->functional().isSpin() ? 2 : 1) + s);
                mrcpp::print::tree(2, "XC v_tau operator", v_tau.getNNodes(), v_tau.getSizeNodes(), t);
            }
        }
    }
    mrcpp::clear(xc_out, true);
    mrcpp::print::footer(3, timer, 2);
}

/** @brief Clears all data in the XCPotential object */
void XCPotential::clear() {
    this->energy = 0.0;
    for (auto &rho : this->densities) rho.free();
    mrcpp::clear(this->potentials, true);
    for (int s = 0; s < 2; s++) {
        this->tauOperator[s].clear();              // clear the derivative operators (avoids ~QMOperator error)
        this->tauOperator[s] = RankZeroOperator(); // drops refs; v_tau itself is cleared below
        this->tauPotential[s].clear();
        // RankZeroOperator::clear() only resets the precision, and operator=(QMOperator_p)
        // APPENDS to the expansion. Without this reset every setup() added another v_tau
        // term, so after n SCF iterations the applied potential was v_tau^(1)+...+v_tau^(n).
        this->tauPotential[s] = RankZeroOperator();
    }
    clearApplyPrec();
}

Density &XCPotential::getDensity(DensityType spin, int pert_idx) {
    int dens_idx = -1;
    if (spin == DensityType::Total) {
        if (pert_idx == 0) dens_idx = 0;
        if (pert_idx == 1) dens_idx = 3;
    } else if (spin == DensityType::Alpha) {
        if (pert_idx == 0) dens_idx = 1;
        if (pert_idx == 1) dens_idx = 4;
    } else if (spin == DensityType::Beta) {
        if (pert_idx == 0) dens_idx = 2;
        if (pert_idx == 1) dens_idx = 5;
    } else {
        NOT_IMPLEMENTED_ABORT;
    }
    if (dens_idx < 0) MSG_ABORT("Invalid density index");
    if (dens_idx > static_cast<int>(densities.size())) MSG_ABORT("Invalid density index");
    return densities[dens_idx];
}

/** @brief Return FunctionTree for the XC spin potential
 *
 * @param[in] type Which spin potential to return (alpha, beta or total)
 */
FunctionTree<3> &XCPotential::getPotential(int spin) {
    int nPots = this->potentials.size();
    if (nPots < 1 or nPots > 2) MSG_ERROR("Invalid potential");

    bool spinFunctional = this->mrdft->functional().isSpin();
    int pot_idx = -1;
    if (spinFunctional and spin == SPIN::Alpha) {
        pot_idx = 0;
    } else if (spinFunctional and spin == SPIN::Beta) {
        pot_idx = 1;
    } else if (not spinFunctional) {
        pot_idx = 0;
    } else if (spinFunctional and spin == SPIN::Paired) {
        this->v_tot = std::make_shared<FunctionTree<3>>(*MRA);
        mrcpp::add(prec(), *this->v_tot, this->potentials);
        return *this->v_tot;
    } else {
        NOT_IMPLEMENTED_ABORT;
    }
    return mrcpp::get_func(this->potentials, pot_idx);
}

/** @brief XCPotentialD1 application
 *
 * @param[in] phi Orbital to which the potential is applied
 *
 * The operator is applied by choosing the correct potential function
 * which is then assigned to the real function part of the operator
 * base-class before the base class function is called.
 */
// E1 (crop plan): absolute crop of the tau term -1/2 div(v_tau grad phi) at the SCF orbital precision (meta-GGA only)
static void cropTauTerm(Orbital &Tphi, double prec) {
    FunctionTree<3> &t = Tphi.real();
    const int n0 = t.getNNodes();
    const int chunks = t.crop(prec, 1.0, true);
    if (Printer::getPrintLevel() == 2) println(2, " crop Tphi prec " << prec << " nodes " << n0 << " -> " << t.getNNodes() << " ret " << chunks);
}

Orbital XCPotential::apply(Orbital phi) {
    QMPotential &V = *this;
    if (V.hasImag()) MSG_ERROR("Imaginary part of XC potential non-zero");

    FunctionTree<3> &pot = getPotential(phi.spin());
    V.setReal(&pot);
    Orbital Vphi = QMPotential::apply(phi);
    V.setReal(nullptr);
    const int s = (this->mrdft->functional().isSpin() and phi.spin() == SPIN::Beta) ? 1 : 0; // as in getPotential()
    if (this->tauOperator[s].size() > 0) { // meta-GGA: add -1/2 div(v_tau grad phi)
        Timer t_tau;
        Orbital Tphi = this->tauOperator[s](phi);
        if (Printer::getPrintLevel() == 2) mrcpp::print::tree(2, "tau term T phi", Tphi.getNNodes(), Tphi.getSizeNodes(), t_tau.elapsed());
        cropTauTerm(Tphi, prec());
        Vphi.add(1.0, Tphi);
        if (Printer::getPrintLevel() == 2) mrcpp::print::tree(2, "V_xc phi", Vphi.getNNodes(), Vphi.getSizeNodes(), t_tau.elapsed());
    }
    return Vphi;
}

Orbital XCPotential::dagger(Orbital phi) {
    QMPotential &V = *this;
    if (V.hasImag()) MSG_ERROR("Imaginary part of XC potential non-zero");

    FunctionTree<3> &pot = getPotential(phi.spin());
    V.setReal(&pot);
    Orbital Vphi = QMPotential::dagger(phi);
    V.setReal(nullptr);
    // dagger() applies the same operator as apply(): this equals the adjoint only for an antisymmetric tau
    // derivative (bspline), for which -1/2 div(v_tau grad) is Hermitian (QMDerivative::dagger is not implemented).
    const int s = (this->mrdft->functional().isSpin() and phi.spin() == SPIN::Beta) ? 1 : 0; // as in getPotential()
    if (this->tauOperator[s].size() > 0) {
        Orbital Tphi = this->tauOperator[s](phi);
        cropTauTerm(Tphi, prec());
        Vphi.add(1.0, Tphi);
    }
    return Vphi;
}

QMOperatorVector XCPotential::apply(QMOperator_p &O) {
    (void)O;
    NOT_IMPLEMENTED_ABORT;
}

} // namespace mrchem
