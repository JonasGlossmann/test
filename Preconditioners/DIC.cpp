//
// Created by jonas on 18.11.2024.
//

#include "DIC.h"
#include <iostream>

#include "../Matrix Management/MatrixManagement.h"

DIC::DIC(COOMatrixSorted A_ext): A(A_ext) {
    rep.startTimer();
    this->D = A_ext.diagonal();
    this->U_A = A_ext.getStrictUpperTriangularPart(true);

    for (auto &[row, col, val]: this->U_A) {
        this->D.data[col] -= val * val * this->D.data[row];
#if defined(NUMBER_CALCULATIONS_TRACKING)
        rep.initialNumberReport(0,1,2,0);
#endif
    }

#if defined(NUMBER_CALCULATIONS_TRACKING)
    rep.initialNumberReport(0,0,0,this->D.size);
#endif
    this->D = 1.0 / this->D;
    rep.creationTimerStop();
}


DenseVector DIC::apply(DenseVector residual) {
    rep.startTimer();
    //Forward substitution
    DenseVector result = residual * this-> D;

#if defined(NUMBER_CALCULATIONS_TRACKING)
    rep.applicationNumberReport(0,0,this->D.size,0);
#endif

    for(auto& [row, col, val] : this->U_A) {
        result.data[row] -= val * result.data[col] * this->D.data[row];
#if defined(NUMBER_CALCULATIONS_TRACKING)
        rep.applicationNumberReport(0,1,2,0);
#endif

    }
    //backward substitution
    for (int idx = this->U_A.size() - 1; idx > -1; --idx) {
        auto &[row, col, val] = this->U_A[idx];

        result.data[col] -= this->D.data[col] * val * result.data[row];
#if defined(NUMBER_CALCULATIONS_TRACKING)
        rep.applicationNumberReport(0,1,2,0);
#endif
    }
    rep.applicationTimerStop();
    return result;
}

