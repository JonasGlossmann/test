//
// Created by jonas on 03.04.2025.
//

#ifndef ILUK_BASICCPP_STANDARD_ORDER_H
#define ILUK_BASICCPP_STANDARD_ORDER_H
#include "Preconditioner.h"
#include "../Matrix Management/COOMatrixSorted.h"


class Iluk_basiccpp_standard_order final :public Preconditioner{

public:
    std::vector<double> L;
    std::vector<int> L_col;
    std::vector<int> L_row_ptr;
    std::vector<double> U;
    std::vector<int> U_col;
    std::vector<int> U_row_ptr;

    Iluk_basiccpp_standard_order(std::vector<double> A, std::vector<int> A_row_ptr, std::vector<int> A_col, int level);
    DenseVector apply(DenseVector residual) override;

    void initial_copy_row_by_index(size_t index, const std::vector<double> &A, const std::vector<int> &A_row_ptr,
                                   const std::vector<int> &A_col, std::vector<double> &a_index,
                                   std::vector<size_t> &a_index_col, std::vector<double> &diags);

    static void copy_row_by_index(size_t index, const std::vector<double> &A, const std::vector<int> &A_row_ptr,
                                  const std::vector<int> &A_col, std::vector<double> &a_index,
                                  std::vector<size_t> &a_index_col, std::vector<double> &diags);

    void jloop(double a_ik, int a_ik_lvl, size_t i, size_t kp1, std::vector<double> &a_i,
               std::vector<size_t> &a_i_col, std::vector<int> &a_i_lvl, std::vector<double> &a_k,
               std::vector<size_t> &a_k_col, std::vector<int> &a_k_lvl, std::vector<double> &diags);
};



#endif //ILUK_BASICCPP_STANDARD_ORDER_H
