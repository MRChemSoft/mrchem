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
}

double Functional::amountEXX() const {
    return xclib->getAmountExx();
}

void Functional::evaluate_data(const Eigen::MatrixXd &inp, Eigen::MatrixXd &out) const {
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
    // NB: the data is stored colomn major, i.e. two consecutive points of for example energy density, are not consecutive in memory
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

void Functional::makepot(const mrcpp::FunctionTreeVector<3> &inp, const std::vector<mrcpp::FunctionNode<3> *> &xcNodes) const {
    if (this->log_grad) { MSG_ERROR("log_grad not implemented"); } // see Functional::log_grad

    mrcpp::NodeIndex<3> nodeIdx = xcNodes[0]->getNodeIndex();
    mrcpp::FunctionTree<3> *rho0 = std::get<1>(inp[0]);
    mrcpp::MWNode<3> node(rho0->getNode(nodeIdx), true, false); // copy node from rho, but do not copy coef
    int ncoefs = rho0->getTDim() * rho0->getKp1_d();
    int spinsize = densityChannels();
    int xclib_inpsize = numIn();

    Eigen::MatrixXd xclib_inp(ncoefs, xclib_inpsize); // input for the XC library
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

                // derive rho and put result into xclib_inp aka node
                derivcalcs[d]->calcNode(rhoNode, node);
                // make cv representation of gradient of density
                node.mwTransform(mrcpp::Reconstruction);
                node.cvTransform(mrcpp::Forward);
            }
        }
    }

    // send rho and grad rho to the XC library
    Eigen::MatrixXd xc_out = Functional::evaluate(xclib_inp);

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
    int ctrsize = inp.size() - spinsize; // number of higher-order inputs (each: density + 3 gradient components if usesGradients())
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

    Eigen::MatrixXd Ctrout = contract(xc_out, d_data); // size output: LDA=1, GGA=4, spin *2

    // postprocess
    // For spin GGA:
    // f_xc         : out[0] = inp[0]
    // df_xc/drho_a : out[1] = inp[1] - div(inp[3,4,5])
    // df_xc/drho_b : out[2] = inp[2] - div(inp[6,7,8])
    int xc_outsize = densityChannels() + 1;
    for (int i = 0; i < xc_outsize; i++) {
        // from cv to node values
        node.attachCoefs(Ctrout.col(i).data());
        node.cvTransform(mrcpp::Backward);
        node.mwTransform(mrcpp::Compression);
        for (int j = 0; j < ncoefs; j++) xcNodes[i]->getCoefs()[j] = Ctrout(j, i);
        xcNodes[i]->setHasCoefs();
        if (usesGradients() and i > 0) {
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
    node.attachCoefs(coef); // reestablish the original link (for proper destructor behaviour)
}
} // namespace mrdft
