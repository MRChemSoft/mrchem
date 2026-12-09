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

#include "Functional.h"

#include <MRCPP/Printer>

namespace mrdft {

namespace {
constexpr int xc_ref_txt_width = 75; ///< Max line width of the XC references printed in the output
} // namespace

void Functional::print_functional_references() const {
    if (mrcpp::mpi::world_rank != 0) return;
    xclib->printFunctionalReference(xc_ref_txt_width);
    if (isMetaGGA()) println(0, " Meta-GGA lower tau cutoff (relative to tau_unif): " << lower_tau_cutoff);
}

double Functional::amountEXX() const {
    return xclib->getAmountExx();
}

void Functional::evaluate_data(const Eigen::MatrixXd &inp, Eigen::MatrixXd &out) const {
    // Should input be object instead of matrix so we can do inp.gradient()
    // and not deal with specific rows and columns?
    // would also fix problem with knowing length of input matrix
    // could also return functional data object
    int nInp = numIn();
    int nOut = numOut();
    if (nInp != inp.rows()) {
      std::ostringstream oss;
      oss << "Invalid input: expected matrix with " << nInp << " rows, got " << inp.rows() << "!\n";
      MSG_ABORT(oss.str());
    }
    if (nOut != out.rows()) {
      std::ostringstream oss;
      oss << "Invalid output: expected matrix with " << nOut << " rows, got " << out.rows() << "!\n";
      MSG_ABORT(oss.str());
    }
    out.setZero();

    xclib->callLibEval(inp, out);
}

Eigen::MatrixXd Functional::evaluate(const Eigen::MatrixXd &inp) const {
    // For efficiency: transpose inp and out matrices
    // NB: the data is stored column major, i.e. two consecutive points of for example energy density are not consecutive in memory.
    // That means that we cannot extract the energy density data with out.row(0).data() for example.
    Eigen::MatrixXd inp_trans(inp.transpose());
    Eigen::MatrixXd out_trans(numOut(), inp.rows());
    evaluate_data(inp_trans, out_trans);
    return out_trans.transpose();
}

Eigen::MatrixXd Functional::contract(const Eigen::MatrixXd &xc_data, const Eigen::MatrixXd &d_data) const {
    auto nPts = xc_data.rows();
    auto nFcs = getCtrOutputLength();
    Eigen::MatrixXd out_data = Eigen::MatrixXd::Zero(nPts, nFcs);
    out_data.col(0) = xc_data.col(0); // we always keep the energy functional

    for (int i = 0; i < this->xc_mask.rows(); i++) {
        for (int j = 0; j < this->xc_mask.cols(); j++) {
            int xc_idx = this->xc_mask(i, j);
            int d_idx = this->d_mask(j);
            if (d_idx >= 0) {
                // elementwise product of one column of xc_data and d_data
                out_data.col(i + 1) += xc_data.col(xc_idx).cwiseProduct(d_data.col(d_idx));
            } else {
                out_data.col(i + 1) += xc_data.col(xc_idx);
            }
        }
    }
    return out_data;
}

void Functional::makepot(const mrcpp::FunctionTreeVector<3> &inp, const std::vector<mrcpp::FunctionNode<3> *> &xcNodes, double prec) const {
    if (this->log_grad) { MSG_ERROR("log_grad not implemented"); } // see Functional::log_grad

    mrcpp::NodeIndex<3> nodeIdx = xcNodes[0]->getNodeIndex();
    mrcpp::FunctionTree<3> *rho0 = std::get<1>(inp[0]);
    mrcpp::MWNode<3> node(rho0->getNode(nodeIdx), true, false); // copy node from rho, but do not copy coef
    int ncoefs = rho0->getTDim() * rho0->getKp1_d();
    int spinsize = densityChannels();
    int xclib_inpsize = numIn();

    Eigen::MatrixXd xclib_inp(ncoefs, xclib_inpsize); // input for the XC library
    // Meta-GGA: inp is (rho_s, tau_s) or, if XCPotentialD1 supplied grad rho built from the orbital gradients,
    // (rho_s, tau_s, d/dx rho_s, d/dy rho_s, d/dz rho_s), each group ordered by channel s (unpolarized: rho, tau,
    // grad rho; polarized: rho_a, rho_b, tau_a, tau_b, grad rho_a, grad rho_b). Then that grad rho is used instead
    // of differentiating rho, so that it is consistent with tau (built from the same orbital gradients).
    const bool orbital_grad_rho = isMetaGGA() && static_cast<int>(inp.size()) >= spinsize + 4;
    double *coef = node.getCoefs();

    // Derivative calculators and scratch node, built once per call (DerivativeCalculator::calcNode does not depend on the tree)
    std::unique_ptr<mrcpp::DerivativeCalculator<3>> derivcalcs[3];
    std::unique_ptr<mrcpp::MWNode<3>> noded;
    if (usesGradients()) {
        for (int d = 0; d < 3; d++) derivcalcs[d] = std::make_unique<mrcpp::DerivativeCalculator<3>>(d, *this->derivOp, *rho0);
        noded = std::make_unique<mrcpp::MWNode<3>>(rho0->getNode(nodeIdx), true, false);
    }

    for (int i = 0; i < spinsize; i++) {
        // make cv representation of density
        mrcpp::FunctionTree<3> *rho = std::get<1>(inp[i]);
        auto &rhoNode = rho->getNode(nodeIdx); // getNode() locks: call it once, not per coefficient
        const double *rho_coefs = rhoNode.getCoefs();
        // we link into the node, in order to be able to do a mwtransform without copying the data back and forth
        node.attachCoefs(xclib_inp.col(i).data());
        for (int j = 0; j < ncoefs; j++) { xclib_inp(j, i) = rho_coefs[j]; }
        node.mwTransform(mrcpp::Reconstruction);
        node.cvTransform(mrcpp::Forward);
        if (usesGradients()) {
            // make gradient of input
            for (int d = 0; d < 3; d++) {
                node.attachCoefs(xclib_inp.col(spinsize + 3 * i + d).data());
                if (orbital_grad_rho) {
                    mrcpp::FunctionTree<3> *grad_d = std::get<1>(inp[2 * spinsize + 3 * i + d]);
                    const double *grad_coefs = grad_d->getNode(nodeIdx).getCoefs(); // getNode() locks: call it once, not per coefficient
                    for (int j = 0; j < ncoefs; j++) xclib_inp(j, spinsize + 3 * i + d) = grad_coefs[j];
                } else {
                    // derive rho and put result into xclib_inp aka node
                    derivcalcs[d]->calcNode(rhoNode, node);
                }
                // make cv representation of gradient of density
                node.mwTransform(mrcpp::Reconstruction);
                node.cvTransform(mrcpp::Forward);
            }
        }
        if (isMetaGGA()) {
            int tau_col = spinsize * 4 + i;
            int tau_input_index = spinsize + i;

            if (tau_input_index >= static_cast<int>(inp.size())) {
                MSG_ABORT("Functional::makepot: tau input not found in FunctionTreeVector for meta-GGA.\n");
            }

            mrcpp::FunctionTree<3> *tau = std::get<1>(inp[tau_input_index]);
            if (!tau) {
                MSG_ABORT("Functional::makepot: tau pointer is null for meta-GGA.\n");
            }

            node.attachCoefs(xclib_inp.col(tau_col).data());
            const double *tau_coefs = tau->getNode(nodeIdx).getCoefs(); // getNode() locks: call it once, not per coefficient
            for (int j = 0; j < ncoefs; j++) {
                xclib_inp(j, tau_col) = tau_coefs[j];
            }
            node.mwTransform(mrcpp::Reconstruction);
            node.cvTransform(mrcpp::Forward);
        }
    }

    // Meta-GGA input columns for channel s (n = spinsize channels): s rho_s, n + 3 s + (0-2) grad rho_s, 4 n + s tau_s
    // (unpolarized: 0 rho, 1-3 grad rho, 4 tau). Applied per channel s with rho_s > 0:
    // 1) Clamp tau_s >= tau_W,s (1 + 1e-10), tau_W,s = |grad rho_s|^2 / (8 rho_s): numerical noise can violate tau >= tau_W.
    //    The 1e-10 margin keeps Libxc's min(tau_W/tau, 1) on one derivative branch.
    // 2) Smooth lower cutoff (c = lower_tau_cutoff), tau_c = c tau_unif, tau_unif = 3/10 (3 pi^2)^(2/3) rho^(5/3):
    //    tau_eff = tau_c + tau^2 / (4 tau_c) where tau < 2 tau_c, otherwise tau. Keeps v_tau bounded where tau -> 0
    //    at finite rho (e.g. the H2 bond midpoint). The chain rule is applied to the potentials after evaluate().
    //    Polarized: tau_unif,s = tau_unif(2 rho_s) / 2 (spin scaling), i.e. tau_unif(n rho_s) / n for both cases,
    //    so a closed shell (rho_s = rho/2, tau_s = tau/2) gets x and tau_eff,s = tau_eff/2 as in the unpolarized case.
    std::vector<double> smooth_x;  // x = tau_s/tau_c at points with x < 2, else -1 (not smoothed); index s * ncoefs + j
    std::vector<double> smooth_tc; // tau_c at those points
    std::vector<char> smooth_rel;  // 1 if tau_c is the relative (rho dependent) floor, 0 if the precision floor
    if (isMetaGGA()) {
        if (lower_tau_cutoff > 0.0) {
            smooth_x.assign(spinsize * ncoefs, -1.0);
            smooth_tc.assign(spinsize * ncoefs, 0.0);
            smooth_rel.assign(spinsize * ncoefs, 0);
        }
        // Precision floor for tau in this node, with the same form as rho_min below: the error of a derivative of a
        // function known to prec grows like prec / h = prec 2^scale
        const double tau_eps = prec * std::pow(2.0, nodeIdx.getScale() - 0.5);
        for (int s = 0; s < spinsize; s++) {
            const int g_col = spinsize + 3 * s;
            const int tau_col = 4 * spinsize + s;
            for (int j = 0; j < ncoefs; j++) {
                double rho = xclib_inp(j, s);
                if (rho <= 0.0) continue;
                double g2 = xclib_inp(j, g_col) * xclib_inp(j, g_col) + xclib_inp(j, g_col + 1) * xclib_inp(j, g_col + 1) + xclib_inp(j, g_col + 2) * xclib_inp(j, g_col + 2);
                double tau_min = g2 / (8.0 * rho) * (1.0 + 1.0e-10);
                if (xclib_inp(j, tau_col) < tau_min) xclib_inp(j, tau_col) = tau_min;
                if (!smooth_x.empty()) {
                    // tau_c = max(c tau_unif, tau_eps): the relative floor depends on rho (chain rule term
                    // in v_rho below), the precision floor does not
                    double tau_c_rel = lower_tau_cutoff * 2.871234000188191 * std::pow(spinsize * rho, 5.0 / 3.0) / spinsize;
                    bool rel = (tau_c_rel >= tau_eps);
                    double tau_c = rel ? tau_c_rel : tau_eps;
                    double tau = xclib_inp(j, tau_col);
                    if (tau < 2.0 * tau_c) {
                        smooth_x[s * ncoefs + j] = tau / tau_c;
                        smooth_tc[s * ncoefs + j] = tau_c;
                        smooth_rel[s * ncoefs + j] = rel ? 1 : 0;
                        xclib_inp(j, tau_col) = tau_c + tau * tau / (4.0 * tau_c);
                    }
                }
            }
        }
    }

    // send rho, grad rho (and tau) to the XC library
    Eigen::MatrixXd xc_out = Functional::evaluate(xclib_inp);

    // Chain rule for the smooth cutoff (meta-GGA output columns: 0 f, 1 + s dF/drho_s, 1 + n + 3 s + (0-2)
    // dF/d(grad rho_s), 1 + 4 n + s dF/dtau_s; unpolarized: 0 f, 1 dF/drho, 2-4 dF/d(grad rho), 5 dF/dtau):
    // with tau_eff(rho_s, tau_s),
    //   v_tau = dF/dtau_eff * x/2,   v_rho += dF/dtau_eff * (1 - x^2/4) * (5/3) tau_c / rho.
    if (!smooth_x.empty()) {
        for (int s = 0; s < spinsize; s++) {
            const int vtau_col = 1 + 4 * spinsize + s;
            for (int j = 0; j < ncoefs; j++) {
                double x = smooth_x[s * ncoefs + j];
                if (x < 0.0) continue;
                double rho = xclib_inp(j, s);
                double f_tau = xc_out(j, vtau_col);
                if (smooth_rel[s * ncoefs + j]) xc_out(j, 1 + s) += f_tau * (1.0 - 0.25 * x * x) * (5.0 / 3.0) * smooth_tc[s * ncoefs + j] / rho; // d tau_c/d rho = 0 for the precision floor
                xc_out(j, vtau_col) = f_tau * 0.5 * x;
            }
        }
    }

    // Meta-GGA: screen the low-density tail, where the functional is evaluated on numerical
    // noise (rho < 1e-15 gave v_tau ~ 1e10-1e24 and SCF divergence). Rows are grid points.
    // Polarized: zero the row where rho_a + rho_b < rho_min, and in addition the potentials of channel s
    // (v_rho_s, dF/d(grad rho_s), v_tau_s) where 2 rho_s < rho_min (spin-scaled: a closed shell is screened
    // as in the unpolarized case). The energy density is only screened by the total density.
    if (isMetaGGA()) {
        // const double rho_min = prec*std::pow(2.0, (nodeIdx.getScale()-0.5));//std::max(this->cutoff, 1.0e-10);
        const double rho_min = prec*std::pow(2.0, (nodeIdx.getScale()-0.5));

        for (int j = 0; j < ncoefs; j++) {
            double rho_tot = 0.0;
            for (int s = 0; s < spinsize; s++) rho_tot += xclib_inp(j, s);

            if (rho_tot < rho_min) {
                xc_out.row(j).setZero();
                continue;
            }
            if (!isSpin()) continue;
            for (int s = 0; s < spinsize; s++) {
                if (spinsize * xclib_inp(j, s) >= rho_min) continue;
                xc_out(j, 1 + s) = 0.0;
                for (int d = 0; d < 3; d++) xc_out(j, 1 + spinsize + 3 * s + d) = 0.0;
                xc_out(j, 1 + 4 * spinsize + s) = 0.0;
            }
        }
    }

    // make gradient of the higher order densities
    // layout per higher-order rho when gradients are used:
    //   1 density value + 3 spatial gradient components (x, y, z)
    // order in inp / d_data:
    //   rho_a_1
    //   rho_b_1
    //   drho_a_1/dx
    //   drho_a_1/dy
    //   drho_a_1/dz
    //   drho_b_1/dx
    //   drho_b_1/dy
    //   drho_b_1/dz
    // Meta-GGA: the inputs after rho are tau and grad rho, not higher-order densities
    // (meta-GGA response is not implemented, XCPotentialD2 aborts).
    int ctrsize = isMetaGGA() ? 0 : inp.size() - spinsize; // number of higher-order inputs (each: density + 3 gradient components if usesGradients())
    int d_datasize = ctrsize;
    if (usesGradients()) d_datasize *= 4; // 1 density + 3 gradient components for each higher-order rho
    Eigen::MatrixXd d_data = Eigen::MatrixXd::Zero(ncoefs, d_datasize);
    if (d_datasize > 0) {
        for (int i = 0; i < ctrsize; i++) {
            // make cv representation of density
            mrcpp::FunctionTree<3> *rho = std::get<1>(inp[i + spinsize]);
            // we link into the node, in order to be able to do a mwtransform without copying the data back and forth
            auto &rhoNode = rho->getNode(nodeIdx); // getNode() locks: call it once, not per coefficient
            const double *rho_coefs = rhoNode.getCoefs();
            node.attachCoefs(d_data.col(i).data());
            for (int j = 0; j < ncoefs; j++) d_data(j, i) = rho_coefs[j];
            node.mwTransform(mrcpp::Reconstruction);
            node.cvTransform(mrcpp::Forward);
            if (usesGradients()) {
                // make gradient of input
                for (int d = 0; d < 3; d++) {
                    node.attachCoefs(d_data.col(ctrsize + 3 * i + d).data());
                    derivcalcs[d]->calcNode(rhoNode, node);
                    // make cv representation of gradient of density
                    node.mwTransform(mrcpp::Reconstruction);
                    node.cvTransform(mrcpp::Forward);
                }
            }
        }
    }

    // Meta-GGA (order 1 only): the library output is already (f, dF/drho, dF/d(grad rho) (3), dF/dtau);
    // there is nothing to contract
    Eigen::MatrixXd Ctrout = isMetaGGA() ? xc_out : contract(xc_out, d_data); // size output: LDA=1, GGA=4, spin *2

    // postprocess
    // For spin GGA:
    // f_xc         : out[0] = inp[0]
    // df_xc/drho_a : out[1] = inp[1] - div(inp[3,4,5])
    // df_xc/drho_b : out[2] = inp[2] - div(inp[6,7,8])
    // Meta-GGA has the GGA layout in columns 0 .. 3 n, plus v_tau_s = dF/dtau_s in column 1 + 4 n + s
    // (-> xcNodes[1 + n + s]; unpolarized: column 5 -> xcNodes[2]). Meta-GGA also stores the raw
    // W_{s,d} = dF/d(grad rho_s)_d (column 1 + n + 3s + d) -> xcNodes[1 + 2n + 3s + d]
    int xc_outsize = densityChannels() + 1;
    for (int i = 0; i < xc_outsize; i++) {
        // from cv to node values
        node.attachCoefs(Ctrout.col(i).data());
        node.cvTransform(mrcpp::Backward);
        node.mwTransform(mrcpp::Compression);
        for (int j = 0; j < ncoefs; j++) xcNodes[i]->getCoefs()[j] = Ctrout(j, i);
        xcNodes[i]->setHasCoefs();
        // Meta-GGA: no node-local divergence here; -div(W) is taken globally with getTauDerivOp() in MRDFT::evaluate
        if (usesGradients() and i > 0 and !isMetaGGA()) {
            for (int d = 0; d < 3; d++) {
                node.attachCoefs(Ctrout.col(xc_outsize + 3 * (i - 1) + d).data());
                node.cvTransform(mrcpp::Backward);
                node.mwTransform(mrcpp::Compression);
                node.calcNorms();
                derivcalcs[d]->calcNode(node, *noded);
                // xcNodes[i] = Ctrout[i] - div(Ctrout[d_i])
                for (int j = 0; j < ncoefs; j++) xcNodes[i]->getCoefs()[j] -= noded->getCoefs()[j];
            }
        }
    }
    if (isMetaGGA()) {
        if (static_cast<int>(xcNodes.size()) < 1 + 5 * spinsize) MSG_ABORT("Functional::makepot: meta-GGA output vector too small for tau potential.");
        for (int s = 0; s < spinsize; s++) {
            const int vtau_col = 1 + 4 * spinsize + s;
            node.attachCoefs(Ctrout.col(vtau_col).data());
            node.cvTransform(mrcpp::Backward);
            node.mwTransform(mrcpp::Compression);
            for (int j = 0; j < ncoefs; j++) xcNodes[xc_outsize + s]->getCoefs()[j] = Ctrout(j, vtau_col);
            xcNodes[xc_outsize + s]->setHasCoefs();
            for (int d = 0; d < 3; d++) {
                const int w_col = xc_outsize + 3 * s + d;
                node.attachCoefs(Ctrout.col(w_col).data());
                node.cvTransform(mrcpp::Backward);
                node.mwTransform(mrcpp::Compression);
                const int w_idx = 1 + 2 * spinsize + 3 * s + d;
                for (int j = 0; j < ncoefs; j++) xcNodes[w_idx]->getCoefs()[j] = Ctrout(j, w_col);
                xcNodes[w_idx]->setHasCoefs();
                xcNodes[w_idx]->calcNorms(); // W is differentiated in MRDFT::evaluate: the derivative skips components with zero norm
            }
        }
    }
    node.attachCoefs(coef); // reestablish the original link (for proper destructor behaviour)
}
} // namespace mrdft
