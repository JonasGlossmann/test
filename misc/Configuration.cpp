//
// Created by jonas on 20.05.2025.
//

#include "Configuration.h"


Configuration& Configuration::getInstance() {
    static Configuration instance ;
    return instance;
}

std::string Configuration::get_matrix_root_directory() {
        return this->files_root_directory + (this->matrix_folder);
}

std::string Configuration::get_b_vec_filename() {
    return this->b_vec_filename;
}

std::string Configuration::get_mtx_filename() {
    return this->mtx_filename;
}

std::string Configuration::get_x_startvec_filename() {
    return this->x_startvec_filename;
}

std::string Configuration::get_report_directory() {
    return this->files_root_directory +this->report_folder;
}
