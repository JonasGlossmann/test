//
// Created by jonas on 03.04.2025.
//

#ifndef ILUK_MODERNCPP_STANDARD_ORDER_TEST_H
#define ILUK_MODERNCPP_STANDARD_ORDER_TEST_H

#include "../../Preconditioners/Iluk_moderncpp_standard_order.h"
#include "../../Preconditioners/Ilu_k_matlab_order.h"
#include "../TestingTools/TestingTools.h"


inline void testing_grounds() {
}

inline void check_LU(Ilu_k& expected_precon, Iluk_moderncpp_standard_order & actual_precon) {

    for (int i=0;i<expected_precon.L.size();++i) {
        if(actual_precon.L[i].row == 101 && actual_precon.L[i].col == 101) {
            auto value1 = actual_precon.L[i];
            auto value2 = expected_precon.L[i];
            std::cout << value1.row << " " << value1.col << std::endl;
        }
    }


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

inline void moderncpp_standard_order_correct_lvl0_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 0);
    auto actual_precon = Iluk_moderncpp_standard_order(test_A,A.cols, 0);


    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl0_decomposition_test"<< std::endl;
}

inline void moderncpp_standard_order_correct_lvl1_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 1);
    auto actual_precon = Iluk_moderncpp_standard_order(test_A,A.cols, 1);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl1_decomposition_test"<< std::endl;
}

inline void moderncpp_standard_order_correct_lvl2_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 2);
    auto actual_precon = Iluk_moderncpp_standard_order(test_A,A.cols, 2);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl2_decomposition_test"<< std::endl;
}

inline void moderncpp_standard_order_correct_lvl3_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 3);
    auto actual_precon = Iluk_moderncpp_standard_order(test_A,A.cols, 3);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl3_decomposition_test"<< std::endl;
}




inline void iluk_moderncpp_standard_order_test() {
    //testing_grounds();
    //moderncpp_standard_order_correct_lvl0_decomposition_test();
    moderncpp_standard_order_correct_lvl1_decomposition_test();
    moderncpp_standard_order_correct_lvl2_decomposition_test();
    moderncpp_standard_order_correct_lvl3_decomposition_test();
}
#endif //ILUK_MODERNCPP_STANDARD_ORDER_TEST_H
