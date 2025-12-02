

#include <iostream>

#include "Matrix Management/MatrixManagement.h"
#include "misc/Configuration.h"
#include "misc/TimeControl.h"
#include "Preconditioners/DIC.h"
#include "Preconditioners/Ilu_k.h"
#include "Preconditioners/Ilu_k_light.h"
#include "Preconditioners/Ilu_k_moderncpp_alternative_standard_order.h"
#include "Solver/PCG.h"
#include "Tests/TestMain.h"

void calculate_iluk(const COOMatrixSorted &matrix, const DenseVector &rhs, const DenseVector& startvector, const int lvl) {
    //first implemented iluk
    Reporting& rep = Reporting::getInstance();
    PCG Solver;
    rep.startCompleteTimer();
    PcgSolution result = Solver.calculate(matrix, rhs, startvector,
                                  std::optional<std::shared_ptr<Preconditioner> >(new Ilu_k(matrix,lvl)));
    rep.stopCompleteTimer();
    auto& [iter, sol] = result;
    rep.finishNumbers(iter,matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("Ilu_k_"+ std::to_string(lvl));

    //iluk basiccpp standard order
    CSRMatrix csr_matrix(matrix);
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Iluk_basiccpp_standard_order(csr_matrix.val,
                                                            csr_matrix.rowPtr,csr_matrix.colIndex,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("ILU("+ std::to_string(lvl) + ") based on CSR matrix with level filtering after calculation");

    //iluk moderncpp standard order
    std::vector<MatrixEntry> matrix_in_vector = matrix.getFullMatrix(false);
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Iluk_moderncpp_standard_order(matrix_in_vector,matrix.cols,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("ILU(" + std::to_string(lvl) + ") based on COO matrix with level filtering after calculation" );

    //iluk moderncpp reverse order
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Ilu_k_moderncpp_reverse_order(matrix_in_vector,matrix.cols,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("ILU(" + std::to_string(lvl) + ") based on COO matrix with preceded level calculation" );


    //iluk alternative moderncpp standard order
    /*
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Ilu_k_moderncpp_alternative_standard_order(matrix,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("second edition ILU(" + std::to_string(lvl) + ") based on COO matrix with preceded level calculation" );
    */
    //todo currently broken

    //iluk light
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Ilu_k_light(matrix,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("ILU(" + std::to_string(lvl) + ") light" );

    //iluk matlab
    rep.startCompleteTimer();
    result = Solver.calculate(matrix, rhs, startvector,
    std::optional<std::shared_ptr<Preconditioner> >(new Ilu_k_matlab_order(matrix,lvl)));
    rep.stopCompleteTimer();
    rep.finishNumbers(iter, matrix.getFullMatrix(true).size(),
                      matrix.rows);
    rep.createReport("Ilu_k_matlab" + std::to_string(lvl));

}

void runMatrix(MatrixTriple& triple, bool blank, bool dic, bool Ilu_0, bool Ilu_1, bool Ilu_2, bool Ilu_3) {
    PCG Solver;

    auto& [matrix, rhs, startvector] = triple;
    Reporting& rep = Reporting::getInstance();

    if (blank) {
        std::cout <<"No preconditioner:"  << std::endl;

        rep.startCompleteTimer();
        auto [iter, sol] = Solver.calculate(matrix, rhs, startvector);
        rep.stopCompleteTimer();
        rep.startTimer();
        rep.creationTimerStop();
        rep.addPreconSize(0);
        rep.finishNumbers(iter,matrix.getFullMatrix(true).size(),matrix.rows);
        rep.createReport("No Preconditioner");

    }

    if (dic) {
        std::cout <<"DIC preconditioning:"  << std::endl;

        rep.startCompleteTimer();
        auto [iter, sol] = Solver.calculate(matrix, rhs, startvector,
                                              std::optional<std::shared_ptr<Preconditioner> >(new DIC(matrix)));
        rep.stopCompleteTimer();
        rep.finishNumbers(iter,matrix.getFullMatrix(true).size(),matrix.rows);
        rep.addPreconSize(matrix.rows);
        rep.createReport("DIC");

    }

    if (Ilu_0) {
        std::cout <<"ILU preconditioning with level of Fill = 0:"  << std::endl;

        calculate_iluk(matrix, rhs, startvector, 0);

        std::cout << std::endl;
    }

    if (Ilu_1) {
        std::cout <<"ILU preconditioning with level of Fill = 1:"  << std::endl;

        calculate_iluk(matrix, rhs, startvector, 1);

        std::cout << std::endl;
    }

    if (Ilu_2) {
        std::cout <<"ILU preconditioning with level of Fill = 2:"  << std::endl;

        calculate_iluk(matrix, rhs, startvector, 2);

        std::cout << std::endl;
    }

    if (Ilu_3) {
        std::cout <<"ILU preconditioning with level of Fill = 3:"  << std::endl;

        calculate_iluk(matrix, rhs, startvector, 3);

        std::cout << std::endl;
    }

}

int main() {
    Configuration& config = Configuration::getInstance();
    Reporting::resetAllReports();
    //todo
    //testMain();
    std::cout << "building matrix library" << std::endl;
    MatrixManagement Matrices(config.get_matrix_root_directory(),
                             config.get_mtx_filename(),
                             config.get_b_vec_filename(),
                             config.get_x_startvec_filename());
    int currentMatrix = 0;
    while (Matrices.validIndex()) {
        std::cout << "reading matrix " <<currentMatrix << std::endl;
        auto triple = Matrices.getMatrix();
        std::cout << "solving matrix \n" << std::endl;
        runMatrix(triple, true, true, true, true, true, true);

        //system("pause");

        Matrices.next();
        currentMatrix++;
    }


    return 0;
}
