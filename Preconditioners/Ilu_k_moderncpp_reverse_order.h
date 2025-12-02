//
// Created by jonas on 02.06.2025.
//

#ifndef ILU_K_MODERNCPP_REVERSE_ORDER_H
#define ILU_K_MODERNCPP_REVERSE_ORDER_H
#include "Preconditioner.h"


class Ilu_k_moderncpp_reverse_order final : public Preconditioner {

    static void get_row_by_index(int row_number, size_t &index, const std::vector<MatrixEntry> &matrix,
                                 std::vector<MatrixEntry> &row_return);

    void copy_first_row(const std::vector<MatrixEntry> &A_old, std::vector<MatrixEntry> &A_new,
                        std::vector<size_t> &A_new_row_ptr, std::vector<MatrixEntry> &U, std::vector<double> &diags,
                        size_t &index);

public:
    std::vector<MatrixEntry> L;
    std::vector<MatrixEntry> U;

    void jloop(int allowed_level, int k, std::vector<MatrixLevel> &a_i_lvl, std::vector<MatrixLevel> &a_k_lvl,
               int a_ik_lvl);

    Ilu_k_moderncpp_reverse_order(std::vector<MatrixEntry>& A_ext, size_t a_cols, int level);



    DenseVector apply(DenseVector residual) override;
};



#endif //ILU_K_MODERNCPP_REVERSE_ORDER_H
