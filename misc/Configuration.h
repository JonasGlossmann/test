//
// Created by jonas on 20.05.2025.
//

#ifndef CONFIGURATION_H
#define CONFIGURATION_H
#include <memory>


class Configuration {
private:
    Configuration() = default;

    std::string files_root_directory = R"(C:\Users\jonas\Desktop\Bachelorarbeit\)";

#ifdef NUMBER_CALCULATIONS_TRACKING
    std::string report_folder = "Iteration_Report";
#else
    std::string report_folder = "Performance_Report";
#endif

    std::string matrix_folder = "Matrizen";
    std::string mtx_filename = "p_local_A.mtx";
    std::string b_vec_filename = "p_rhs.mtx";
    std::string x_startvec_filename = "p_initial_guess.mtx";


public:
    //Delete copy/move semantics
    Configuration(const Configuration&) = delete;
    Configuration(Configuration&&) = delete;
    Configuration& operator=(const Configuration&) = delete;
    Configuration& operator=(Configuration&&) = delete;

    static Configuration& getInstance();

    std::string get_matrix_root_directory();
    std::string get_mtx_filename();
    std::string get_b_vec_filename();
    std::string get_x_startvec_filename();
    std::string get_report_directory();

};



#endif //CONFIGURATION_H
