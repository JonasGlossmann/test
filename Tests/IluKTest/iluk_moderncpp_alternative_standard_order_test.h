//
// Created by jonas on 24.06.2025.
//

#ifndef ILUK_MODERNCPP_ALTERNATIVE_STANDARD_ORDER_TEST_H
#define ILUK_MODERNCPP_ALTERNATIVE_STANDARD_ORDER_TEST_H

#include "../../Preconditioners/Ilu_k_moderncpp_alternative_standard_order.h"
#include "../../Preconditioners/Iluk_moderncpp_standard_order.h"
#include "../../Preconditioners/Ilu_k.h"
#include "../TestingTools/TestingTools.h"

inline void check_LU(Ilu_k& expected_precon, Ilu_k_moderncpp_alternative_standard_order & actual_precon) {


    for (int i = 0; i< expected_precon.L.size(); i++) {
        std::ostringstream oss;
        oss << std::setprecision(56)  // Full precision for double
            << "expected " << expected_precon.L[i].value
            << ", got: " << actual_precon.L[i].value
            << " at " << actual_precon.L[i].row
            << " " << actual_precon.L[i].col;

        debug_assert(expected_precon.L[i].value, actual_precon.L[i].value,oss.str());
    }



    for (int i = 0; i< expected_precon.U.size(); i++) {
        std::ostringstream oss;
        oss << std::setprecision(56)  // Full precision for double
            << "expected " << expected_precon.U[i].value
            << ", got: " << actual_precon.U[i].value
            << " at " << actual_precon.U[i].row
            << " " << actual_precon.U[i].col;

        debug_assert(expected_precon.U[i].value, actual_precon.U[i].value,
            oss.str());
    }

}

inline void moderncpp_alternative_standard_correct_lvl0_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 0);
    auto actual_precon = Ilu_k_moderncpp_alternative_standard_order(matrix, 0);


    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl0_decomposition_test"<< std::endl;
}

inline void moderncpp_alternative_standard_correct_lvl1_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 1);
    auto actual_precon = Ilu_k_moderncpp_alternative_standard_order(matrix, 1);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl1_decomposition_test"<< std::endl;
}

inline void moderncpp_alternative_standard_correct_lvl2_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 2);
    auto actual_precon = Ilu_k_moderncpp_alternative_standard_order(matrix, 2);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl2_decomposition_test"<< std::endl;
}

inline void moderncpp_alternative_standard_correct_lvl3_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 3);
    auto actual_precon = Ilu_k_moderncpp_alternative_standard_order(matrix, 3);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl3_decomposition_test"<< std::endl;
}




inline void iluk_moderncpp_alternative_standard_order_test() {
    //testing_grounds();
    moderncpp_alternative_standard_correct_lvl0_decomposition_test();
    moderncpp_alternative_standard_correct_lvl1_decomposition_test();
    moderncpp_alternative_standard_correct_lvl2_decomposition_test();
    moderncpp_alternative_standard_correct_lvl3_decomposition_test();
}


#endif //ILUK_MODERNCPP_ALTERNATIVE_STANDARD_ORDER_TEST_H
