//
// Created by jonas on 29.06.2025.
//

#ifndef ILU_K_LIGHT_H
#define ILU_K_LIGHT_H

#include "Preconditioner.h"
#include "../Matrix Management/COOMatrixSorted.h"

class Ilu_k_light final :public Preconditioner{
public:
    std::vector<MatrixEntry> L;
    std::vector<MatrixEntry> U;
    Ilu_k_light(COOMatrixSorted A_ext, int level);
    DenseVector apply(DenseVector residual) override;
};



#endif //ILU_K_LIGHT_H
