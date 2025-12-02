//
// Created by jonas on 03.04.2025.
//

#ifndef ILUK_BASICCPP_STANDARD_ORDER_TEST_H
#define ILUK_BASICCPP_STANDARD_ORDER_TEST_H
#include "../../Preconditioners/Iluk_basiccpp_standard_order.h"

inline void check_LU(Ilu_k& expected_precon, Iluk_basiccpp_standard_order & actual_precon) {


    for (int i = 0; i< expected_precon.L.size(); i++) {
        std::ostringstream oss;
        oss << std::setprecision(56)  // Full precision for double
            << "expected " << expected_precon.L[i].value
            << ", got: " << actual_precon.L[i]
            << " at " << i
            << " " << actual_precon.L_col[i];

        debug_assert(expected_precon.L[i].value, actual_precon.L[i],oss.str());
        debug_assert(expected_precon.L[i].col, actual_precon.L_col[i],oss.str());
    }



    for (int i = 0; i< expected_precon.U.size(); i++) {
        std::ostringstream oss;
        oss << std::setprecision(56)  // Full precision for double
            << "expected " << expected_precon.U[i].value
            << ", got: " << actual_precon.U[i]
            << " at " << i
            << " " << actual_precon.U_col[i];

        debug_assert(expected_precon.U[i].value, actual_precon.U[i], oss.str());
        debug_assert(expected_precon.U[i].col, actual_precon.U_col[i],oss.str());
    }

    DenseVector testvec(actual_precon.L_row_ptr.size()-1,1);
    DenseVector testvec2(actual_precon.L_row_ptr.size()-1,1);

    DenseVector actual_result = actual_precon.apply(testvec);
    DenseVector expected_result = expected_precon.apply(testvec2);

    for (int i = 0; i< expected_result.data.size(); i++) {

        std::ostringstream oss;
        oss << std::setprecision(56)  // Full precision for double
            << "expected " << expected_result.data[i]
            << ", got: " << actual_result.data[i]
            << " at " << i;

        debug_assert(expected_result.data[i], actual_result.data[i], oss.str());

    }

}

inline void basiccpp_standard_order_correct_lvl0_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);

    auto expected_precon =  Ilu_k(matrix, 0);
    auto actual_precon = Iluk_basiccpp_standard_order(A.val, A.rowPtr, A.colIndex, 0);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl0_decomposition_test"<< std::endl;
}

inline void basiccpp_standard_order_correct_lvl1_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 1);
    auto actual_precon = Iluk_basiccpp_standard_order(A.val, A.rowPtr, A.colIndex, 1);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl1_decomposition_test"<< std::endl;
}

inline void basiccpp_standard_order_correct_lvl2_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 2);
    auto actual_precon = Iluk_basiccpp_standard_order(A.val, A.rowPtr, A.colIndex, 2);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl2_decomposition_test"<< std::endl;
}

inline void basiccpp_standard_order_correct_lvl3_decomposition_test() {

    auto [matrix, rhs, startvector]  = loadStandardTestingProblem();
    CSRMatrix A(matrix);
    std::vector<MatrixEntry> test_A = matrix.getFullMatrix(false);

    auto expected_precon =  Ilu_k(matrix, 3);
    auto actual_precon = Iluk_basiccpp_standard_order(A.val, A.rowPtr, A.colIndex, 3);

    check_LU(expected_precon, actual_precon);
    std::cout << "passed correct_lvl3_decomposition_test"<< std::endl;
}

inline void iluk_basiccpp_standard_order_test() {
    std::cout << "iluk_basiccpp_standard_order_test" << std::endl;
    //testing_grounds();
    basiccpp_standard_order_correct_lvl0_decomposition_test();
    basiccpp_standard_order_correct_lvl1_decomposition_test();
    basiccpp_standard_order_correct_lvl2_decomposition_test();
    basiccpp_standard_order_correct_lvl3_decomposition_test();
}
#endif //ILUK_BASICCPP_STANDARD_ORDER_TEST_H
