//
// Created by jonas on 06.12.2024.
//

#include "Ilu_k.h"
#include "../misc/TimeControl.h"


Ilu_k::Ilu_k(COOMatrixSorted A_ext, int level) {

    rep.startTimer();
    CSRMatrix A(A_ext);

    std::vector<MatrixEntry> LU =A.iluk(level) ;


    for (const auto [row, col, value] : LU) {
        if (row > col) {
            // Strictly lower triangular part goes to L
            this->L.emplace_back(row, col, value);
        } else {
            // Upper triangular part goes to U
            this->U.emplace_back(row, col, value);
        }
    }

    std::ranges::sort(this->L, [](const MatrixEntry& a, const MatrixEntry& b) {
   return (a.row < b.row) || (a.row == b.row && a.col < b.col);
   });
    rep.creationTimerStop();
    rep.addPreconSize(this->L.size()+ this->U.size());
}

DenseVector Ilu_k::apply(DenseVector residual) {
    rep.startTimer();
    auto res = ForwardBackwardSubstitutionModern(residual, this->L, this->U);
    rep.applicationTimerStop();
    return res;

}


