//
// Created by jonas on 03.04.2025.
//

#include "Iluk_basiccpp_standard_order.h"

#include "../misc/TimeControl.h"

DenseVector Iluk_basiccpp_standard_order::apply(DenseVector residual) {
    rep.startTimer();
    auto result = ForwardBackwardSubstitutionBasic(residual, this->L, this->L_row_ptr, this->L_col,
                                                this->U, this->U_row_ptr, this->U_col);
    rep.applicationTimerStop();
    return result;
}

void Iluk_basiccpp_standard_order::initial_copy_row_by_index(const size_t index, const std::vector<double>& A,
                                                     const std::vector<int>& A_row_ptr, const std::vector<int>& A_col,
                                                     std::vector<double>& a_index, std::vector<size_t>& a_index_col,
                                                     std::vector<double>& diags) {
    const size_t idx_p1 = index +1;
    this->U_row_ptr.emplace_back(0);
    for (size_t i = A_row_ptr[index]; i < A_row_ptr[idx_p1]; i++) {
        auto a_i = A[i];
        auto a_col_i = A_col[i];
        this->U.emplace_back(a_i);
        this->U_col.emplace_back(a_col_i);
        a_index.emplace_back(a_i);
        a_index_col.emplace_back(a_col_i);
        if(index == a_col_i) {
            diags[index] = a_i;
        }
    }
    this->U_row_ptr.emplace_back(this->U.size());
}

void Iluk_basiccpp_standard_order::copy_row_by_index(const size_t index, const std::vector<double>& A,
                                                     const std::vector<int>& A_row_ptr, const std::vector<int>& A_col,
                                                     std::vector<double>& a_index, std::vector<size_t>& a_index_col,
                                                     std::vector<double>& diags) {
    const size_t idx_p1 = index +1;
    for (size_t i = A_row_ptr[index]; i < A_row_ptr[idx_p1]; i++) {
        a_index.emplace_back(A[i]);
        a_index_col.emplace_back(A_col[i]);
        if(index == A_col[i]) {
            diags[index] = A[i];
        }
    }
}

void Iluk_basiccpp_standard_order::jloop(double a_ik, int a_ik_lvl, size_t i, size_t kp1, std::vector<double> &a_i,
                                    std::vector<size_t> &a_i_col, std::vector<int>&a_i_lvl, std::vector<double> &a_k,
                                    std::vector<size_t> &a_k_col, std::vector<int> &a_k_lvl,
                                    std::vector<double> &diags) {
    size_t a_k_starting_index = 0;
    size_t a_k_size = a_k.size();

    while(a_k_starting_index < a_k_size && a_k_col[a_k_starting_index] < kp1) {
        ++a_k_starting_index;
    }

    int index = 0;

    for(size_t j_idx = a_k_starting_index; j_idx < a_k_size; ++j_idx) {

        const size_t a_i_size = a_i.size()-1;
        size_t j = a_k_col[j_idx];
        while (index < a_i_size && a_i_col[index] < j) {
            ++index;
        }
        size_t a_i_colval = a_i_col[index];
        if(a_i_colval == j) {

            a_i[index] -= a_ik*a_k[j_idx];
            a_i_lvl[index] = std::min(a_i_lvl[index], a_ik_lvl + a_k_lvl[j_idx] + 1);
#if defined(NUMBER_CALCULATIONS_TRACKING)
            rep.initialNumberReport(2,1,1,0);
#endif
            if(i == a_i_colval) {
                diags[i] = a_i[index];
            }
        } else {

            const auto tmp = -a_ik*a_k[j_idx];
            a_i.insert(a_i.begin() + index,tmp);
            a_i_col.insert(a_i_col.begin() + index, j);
            a_i_lvl.insert(a_i_lvl.begin() + index, a_ik_lvl + a_k_lvl[j_idx] + 1);
#if defined(NUMBER_CALCULATIONS_TRACKING)
            rep.initialNumberReport(2,1,1,0);
#endif
            if(i == a_i_colval) {
                diags[i] = tmp;
            }
        }

    }

}

Iluk_basiccpp_standard_order::Iluk_basiccpp_standard_order(std::vector<double> A, std::vector<int> A_row_ptr,
                                                        std::vector<int> A_col, int level) {
    rep.startTimer();

    //initialize block
    size_t A_size = A_row_ptr.size()-1;
    std::vector<double> A_new;
    A_new.reserve(A_row_ptr[1]);
    std::vector<size_t> A_new_col;
    A_new_col.reserve(A_row_ptr[1]);
    std::vector<size_t> A_new_row_ptr;
    A_new_row_ptr.reserve(A_row_ptr.size());
    A_new_row_ptr.emplace_back(0);
    std::vector<double> diag(A_size,0);
    this->L_row_ptr.emplace_back(0);
    this->L_row_ptr.emplace_back(0);
    Iluk_basiccpp_standard_order::initial_copy_row_by_index(0, A, A_row_ptr, A_col, A_new, A_new_col,
                                                    diag);
    A_new_row_ptr.emplace_back(A_new.size());
    std::vector<int> A_new_lvl(A_new.size(),0);

    for (size_t i = 1; i < A_size; ++i) {

        size_t diff = A_row_ptr[i+1]- A_row_ptr[i];
        std::vector<double>a_i;
        a_i.reserve(diff);
        std::vector<size_t>a_i_col;
        a_i_col.reserve(diff);
        std::vector<int>a_i_lvl(diff,0);
        Iluk_basiccpp_standard_order::copy_row_by_index(i, A, A_row_ptr, A_col, a_i, a_i_col,
                                                diag);
        size_t k_idx ;

        a_i.emplace_back(0);//dummy element. Needed for correct insert routine in j-loop
        a_i_col.emplace_back(-1);//dummy element
        size_t a_i_size = a_i.size()-1;

        for(k_idx = 0; k_idx < a_i_size && a_i_col[k_idx] < i; ++k_idx) {
            if(a_i_lvl[k_idx]<=level) {
                size_t a_i_colval = a_i_col[k_idx];

                double a_ik = a_i[k_idx] / diag[a_i_colval];
#if defined(NUMBER_CALCULATIONS_TRACKING)
                rep.initialNumberReport(0,0,0,1);
#endif
                this->L.emplace_back(a_ik);
                this->L_col.emplace_back(a_i_colval);
                a_i[k_idx] = a_ik;
                size_t k = a_i_col[k_idx];
                size_t kp1 = k+1;

                std::vector<double>a_k(A_new.begin()+ A_new_row_ptr[k], A_new.begin()+ A_new_row_ptr[kp1]);
                std::vector<size_t>a_k_col(A_new_col.begin()+ A_new_row_ptr[k],
                                        A_new_col.begin()+ A_new_row_ptr[kp1]);
                std::vector<int>a_k_lvl(A_new_lvl.begin()+ A_new_row_ptr[k],
                                        A_new_lvl.begin()+ A_new_row_ptr[kp1]);


                Iluk_basiccpp_standard_order::jloop(a_ik,a_i_lvl[k_idx],i,kp1,a_i,a_i_col,a_i_lvl,a_k,
                                                    a_k_col,a_k_lvl,diag);

                a_i_size = a_i.size()-1;
            }
        }

        a_i.pop_back();
        a_i_col.pop_back();

        this->L_row_ptr.emplace_back(this->L.size());
        while(k_idx<a_i_lvl.size()) {
            auto tmp_lvl =a_i_lvl[k_idx];
            if(tmp_lvl<=level) {
                auto entry = a_i[k_idx];
                auto entry_col = a_i_col[k_idx];
                this->U.emplace_back(entry);
                this->U_col.emplace_back(entry_col);
                A_new.emplace_back(entry);
                A_new_col.emplace_back(entry_col);
                A_new_lvl.emplace_back(tmp_lvl);
            }
            ++k_idx;
        }
        this->U_row_ptr.emplace_back(this->U.size());
        A_new_row_ptr.emplace_back(A_new.size());

    }

    rep.creationTimerStop();
    rep.addPreconSize(this->U.size()+ this->L.size());
}