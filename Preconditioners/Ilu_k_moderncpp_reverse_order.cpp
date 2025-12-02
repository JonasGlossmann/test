//
// Created by jonas on 02.06.2025.
//

#include "Ilu_k_moderncpp_reverse_order.h"

#include <iostream>

#include "../misc/TimeControl.h"

std::vector<MatrixEntry> fill_missing_matrix_entries(
    const std::vector<MatrixEntry>& matrix_entries,
    const std::vector<MatrixLevel>& level_entries)
{
    std::vector<MatrixEntry> result;
    result.reserve(level_entries.size());

    size_t i = 0; // Index for matrix_entries
    size_t j = 0; // Index for level_entries

    while (j < level_entries.size()) {
        const MatrixLevel& level = level_entries[j];

        if (i < matrix_entries.size()) {
            const MatrixEntry& entry = matrix_entries[i];

            if (entry.row == level.row && entry.col == level.col) {
                // Match found
                result.push_back(entry);
                ++i;
            } else if (entry.row < level.row || (entry.row == level.row && entry.col < level.col)) {
                // Matrix entry behind — skip (should not happen if all matches exist only in level_entries)
                ++i;
            } else {
                // No match — fill zero
                result.push_back({level.row, level.col, 0.0});
            }
        } else {
            // Matrix entries exhausted — fill zero
            result.push_back({level.row, level.col, 0.0});
        }

        ++j;
    }

    return result;
}

void Ilu_k_moderncpp_reverse_order::get_row_by_index(const int row_number, size_t& index,
                                                    const std::vector<MatrixEntry>&matrix,
                                                    std::vector<MatrixEntry>& row_return) {
    size_t size = matrix.size();
    while (index < size && matrix[index].row==row_number) {
        auto entry = matrix[index];
        row_return.push_back(entry);
        ++index;
    }
}

void Ilu_k_moderncpp_reverse_order::copy_first_row(const std::vector<MatrixEntry>& A_old, std::vector<MatrixEntry>& A_new,
                    std::vector<size_t>& A_new_row_ptr, std::vector<MatrixEntry>& U, std::vector<double>& diags,
                    size_t& index) {
    for (size_t i = 0; i < A_old.size()&& A_old[i].row == 0; i++) {
        auto entry = A_old[i];
        A_new.push_back(entry);
        U.push_back(entry);
        if(entry.row == entry.col) {
            diags[0] = entry.value;
        }
    }
    A_new_row_ptr.push_back(0);
    A_new_row_ptr.push_back(A_new.size());
    index = A_new_row_ptr[1];
}

//returns a_i_lvl of row i (only works if last returned row was i-1)
void get_initial_row_lvl_by_index(const size_t row_number, size_t& index, std::vector<MatrixEntry>& matrix,
                                  std::vector<MatrixLevel>& row_lvl_return) {
    const size_t size = matrix.size();
    while (index < size && matrix[index].row==row_number) {
        auto [row, col, ignore] = matrix[index];
        row_lvl_return.emplace_back(MatrixLevel(row, col, 0));
        ++index;
    }
}

//returns a_k_lvl of row k (only works if last returned row was 1 to k-1)
void get_row_lvl_by_index(int row_number, size_t& index, std::vector<MatrixLevel>& new_lvl_matrix,
                        std::vector<MatrixLevel>& a_k_lvl) {
    size_t size = new_lvl_matrix.size();
    while (index < size && new_lvl_matrix[index].row<row_number) {
        ++index;
    }
    while (index < size && new_lvl_matrix[index].row==row_number) {
        auto entry = new_lvl_matrix[index];
        a_k_lvl.push_back(entry);
        ++index;
    }
}

void Ilu_k_moderncpp_reverse_order::jloop(int allowed_level, int k, std::vector<MatrixLevel> &a_i_lvl, std::vector<MatrixLevel> &a_k_lvl, int a_ik_lvl)
{
    int current_index = 0;
    const auto end_row = a_k_lvl.size();
    int i = a_i_lvl[0].row;

    int starting_index = 0;
    while(starting_index < end_row &&a_k_lvl[starting_index].col <=k) {
        ++starting_index;
    }

    for (int j_idx = starting_index; j_idx<end_row; ++j_idx) {

        auto& [should_be_k, j, a_kj_lvl] = a_k_lvl[j_idx];

        size_t a_i_size = a_i_lvl.size()-1;
        while(a_i_lvl[current_index].col < j && current_index < a_i_size) {
            ++current_index ;
        }

        if(a_i_lvl[current_index].col == j) {
            int LvlEval = std::ranges::min(a_i_lvl[current_index].lvl,1 + a_ik_lvl + a_k_lvl[j_idx].lvl );
            if(LvlEval <= allowed_level) {
                a_i_lvl[current_index].lvl = LvlEval;
            }
        } else {
            int LvlEval = 1 + a_ik_lvl + a_k_lvl[j_idx].lvl;

            if(LvlEval <= allowed_level) {
                MatrixLevel tmplvl(i, j, LvlEval);
                a_i_lvl.insert(a_i_lvl.begin()+ current_index, tmplvl);
            }
        }
#if defined(NUMBER_CALCULATIONS_TRACKING)
        rep.initialNumberReport(2,0,0,0);
#endif
    }
}

Ilu_k_moderncpp_reverse_order::Ilu_k_moderncpp_reverse_order(std::vector<MatrixEntry>& A, const size_t a_size, const int level) {
    rep.startTimer();
    //calculate level entries

    std::vector<MatrixLevel> lvl_mtx_new;
    std::vector<size_t> lvl_mtx_new_row_ptr;
    size_t obtain_a_i_index = 0;//index for obtaining a_i without the need to iterate through A all the time
    get_initial_row_lvl_by_index(0,obtain_a_i_index,A,lvl_mtx_new);
    lvl_mtx_new_row_ptr.push_back(0);
    lvl_mtx_new_row_ptr.push_back(lvl_mtx_new.size());

    for (size_t i = 1; i <= a_size; ++i) {

        std::vector<MatrixLevel> a_i_lvl;
        get_initial_row_lvl_by_index(i,obtain_a_i_index,A,a_i_lvl);

        a_i_lvl.emplace_back(-1,-1,-1);
        size_t a_i_size = a_i_lvl.size()-1;

        //lvl phase--------------------------------------------------------------------------------

        for (size_t k_idx = 0; k_idx < a_i_size && a_i_lvl[k_idx].col< i; ++k_idx) {
            if(auto & [dump, k, lvl_val] = a_i_lvl[k_idx]; lvl_val <= level) {
                //get a_k lvl
                std::vector<MatrixLevel> a_k_lvl(lvl_mtx_new.begin() + lvl_mtx_new_row_ptr[k],
                                        lvl_mtx_new.begin()+lvl_mtx_new_row_ptr[k+1]);

                Ilu_k_moderncpp_reverse_order::jloop(level,k,a_i_lvl,a_k_lvl,lvl_val);
                a_i_size = a_i_lvl.size()-1;
            }
        }
        a_i_lvl.pop_back();
        lvl_mtx_new.insert(lvl_mtx_new.end(),a_i_lvl.begin(),a_i_lvl.end());
        lvl_mtx_new_row_ptr.push_back(lvl_mtx_new.size());

    }

    //calculation phase ----------------------------------------------------------------------------------------

    std::vector<MatrixEntry> new_A;
    new_A.reserve(lvl_mtx_new.size());
    std::vector<double> diags(a_size);
    std::vector<size_t> new_A_row_ptr;
    new_A_row_ptr.reserve(a_size + 1);

    //copy first row
    obtain_a_i_index = 0; //index for obtaining a_i without the need to iterate through A all the time
    copy_first_row(A, new_A, new_A_row_ptr, this->U, diags, obtain_a_i_index);

    for (size_t i = 1; i <= a_size; ++i) {
        std::vector<MatrixLevel> a_i_lvl(lvl_mtx_new.begin() + lvl_mtx_new_row_ptr[i],
                                        lvl_mtx_new.begin() + lvl_mtx_new_row_ptr[i+1]);

        std::vector<MatrixEntry> old_a_i;
        old_a_i.reserve(a_i_lvl.size());
        get_row_by_index(i,obtain_a_i_index,A,old_a_i);
        std::vector<MatrixEntry> a_i = fill_missing_matrix_entries(old_a_i , a_i_lvl);
        size_t k_idx = 0;
        for (; k_idx < a_i.size() && a_i[k_idx].col<i; ++k_idx) {
            auto&[dump, k, a_ik_val] =a_i[k_idx];
            a_ik_val = a_ik_val/diags[k];
#if defined(NUMBER_CALCULATIONS_TRACKING)
            rep.initialNumberReport(0,0,0,1);
#endif
            this->L.emplace_back(i,k,a_ik_val);


            std::vector<MatrixEntry>a_k(new_A.begin()+ new_A_row_ptr[k],new_A.begin()+new_A_row_ptr[k+1]);
            //moving to j = k+1
            size_t j_idx = 0;
            while (a_i[j_idx].col<=k){++j_idx;}
            size_t a_i_size = a_i.size();
            size_t a_k_size = a_k.size();
            //starting j-loop
            size_t j_index = 0;
            for (; j_idx < a_i_size; ++j_idx) {
                auto& [_, j, a_ij_val] = a_i[j_idx];
                while (j_index < a_k_size -1 && a_k[j_index].col < j) {
                    ++j_index;
                }

                if (a_k[j_index].col == j) {

                    a_ij_val -= a_ik_val*a_k[j_index].value;
#if defined(NUMBER_CALCULATIONS_TRACKING)
                    rep.initialNumberReport(0,1,1,0);
#endif
                    if (i==j){diags[i] = a_ij_val;}
                }
            }
        }
        //adding modified a_i to new matrix
        new_A.insert(new_A.end(),a_i.begin(),a_i.end());
        new_A_row_ptr.push_back(new_A.size());
        this->U.insert(this->U.end(),a_i.begin()+k_idx,a_i.end());
    }

    rep.creationTimerStop();
    rep.addPreconSize(this->U.size()+ this->L.size());
}

DenseVector Ilu_k_moderncpp_reverse_order::apply(DenseVector residual) {
    rep.startTimer();
    auto result = ForwardBackwardSubstitutionModern(residual,this->L, this->U);
    rep.applicationTimerStop();
    return result;
}
