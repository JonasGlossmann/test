//
// Created by jonas on 21.05.2025.
//

#include "Reporting.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>

#include "Configuration.h"

void ensureFolder(const std::filesystem::path& path) {
    if (!std::filesystem::exists(path)) {
        if (std::error_code ec; !std::filesystem::create_directories(path, ec)) {
            std::cerr << "Failed to create folder: " << ec.message() << std::endl;
        }
    }
}

std::string getNextReportNumber(const std::filesystem::path& base_path) {
    int max_number = 0;
    const std::regex number_folder(R"(^\d+$)");

    for (const auto& entry : std::filesystem::directory_iterator(base_path)) {
        if (entry.is_directory()) {
            if (std::string folder_name = entry.path().filename().string();
                std::regex_match(folder_name, number_folder)) {
                try {
                    int num = std::stoi(folder_name);
                    max_number = std::max(max_number, num);
                } catch (...) {
                    // Ignore non-numeric or bad folders
                }
            }
        }
    }

    return std::to_string(max_number + 1);
}

void writeOperationFiles(
    const std::string& prefix, // "creation" or "application"
    const std::filesystem::path& base_path,
    const unsigned long& num_add,
    const unsigned long& num_sub,
    const unsigned long& num_mul,
    const unsigned long& num_div
) {
    std::ofstream(base_path / (prefix + "_number of additions.txt"))       << num_add;
    std::ofstream(base_path / (prefix + "_number of subtractions.txt"))    << num_sub;
    std::ofstream(base_path / (prefix + "_number of multiplications.txt")) << num_mul;
    std::ofstream(base_path / (prefix + "_number of divisions.txt"))       << num_div;
}

void vectorWriter(const std::filesystem::path& base_path, const std::vector<unsigned long>& numbers) {
    std::ofstream base_file(base_path);
    for (const auto& entry : numbers) {
        base_file << entry << '\n';
    }
}

void writeOperationFiles(
    const std::string& prefix, // "creation" or "application"
    const std::filesystem::path& base_path,
    const std::vector<unsigned long>& num_add,
    const std::vector<unsigned long>& num_sub,
    const std::vector<unsigned long>& num_mul,
    const std::vector<unsigned long>& num_div
) {
    vectorWriter(base_path / (prefix + "_number of additions.txt"), num_add);
    vectorWriter(base_path / (prefix + "_number of subtractions.txt"), num_sub);
    vectorWriter(base_path / (prefix + "_number of multiplications.txt"), num_mul);
    vectorWriter(base_path / (prefix + "_number of divisions.txt"), num_div);
}

Reporting& Reporting::getInstance() {
    static Reporting instance ;
    return instance;
}

void Reporting::resetAllReports() {
    Configuration& config = Configuration::getInstance();

    const std::filesystem::path folder = config.get_report_directory();

    std::error_code ec;
    if (std::filesystem::exists(folder)) {
        std::filesystem::remove_all(folder, ec);
    }

    if (ec) {
        std::cerr << "Error removing folder: " << ec.message() << std::endl;
    } else {
        std::cout << "Folder and all contents removed successfully.\n";
    }
}

void Reporting::startTimer() {
    this->startTime = std::chrono::high_resolution_clock::now();
}

void Reporting::applicationTimerStop() {
    this->endTime = std::chrono::high_resolution_clock::now();
    this->application_durations.emplace_back(this->endTime - this->startTime);
#ifdef NUMBER_CALCULATIONS_TRACKING
    this->application_durations.emplace_back(this->endTime - this->startTime);
    this->number_of_additions_list.emplace_back(this->number_of_additions);
    this->number_of_subtractions_list.emplace_back(this->number_of_subtractions);
    this->number_of_multiplications_list.emplace_back(this->number_of_multiplications);
    this->number_of_divisions_list.emplace_back(this->number_of_divisions);
    this->number_of_additions = 0;
    this->number_of_subtractions = 0;
    this->number_of_multiplications = 0;
    this->number_of_divisions = 0;
#endif
}

void Reporting::creationTimerStop() {
    this->endTime = std::chrono::high_resolution_clock::now();
    this->initial_calculation_duration = this->endTime - this->startTime;
}

void Reporting::initialNumberReport(const long add, const long sub, const long mul, const long div) {
    this->initial_number_of_additions += add;
    this->initial_number_of_subtractions += sub;
    this->initial_number_of_multiplications += mul;
    this->initial_number_of_divisions += div;
}

void Reporting::applicationNumberReport(const long add, const long sub, const long mul, const long div) {
    this->number_of_additions += add;
    this->number_of_subtractions += sub;
    this->number_of_multiplications += mul;
    this->number_of_divisions += div;
}

void Reporting::finishNumbers(const long numIter, const long num_A_entries, const long matrix_dimensions) {
    this->number_of_iterations = numIter;
    this->number_A_entries = num_A_entries;
    this->matrix_dimensions = matrix_dimensions;
}

void Reporting::addPreconSize(const long size) {
    this->number_precon_entries = size;
}

void Reporting::resetReport() {
    this->application_durations.clear();

    this->initial_number_of_additions = 0;
    this->initial_number_of_subtractions = 0;
    this->initial_number_of_multiplications = 0;
    this->initial_number_of_divisions = 0;

    this->number_of_additions = 0;
    this->number_of_subtractions = 0;
    this->number_of_multiplications = 0;
    this->number_of_divisions = 0;

    this->number_of_iterations = 0;
    this->number_A_entries = 0;
    this->number_precon_entries = 0;
    this->matrix_dimensions = 0;

    this->number_of_additions_list.clear();
    this->number_of_subtractions_list.clear();
    this->number_of_multiplications_list.clear();
    this->number_of_divisions_list.clear();

    this->startTime = std::chrono::time_point<std::chrono::high_resolution_clock>{};
    this->endTime = std::chrono::time_point<std::chrono::high_resolution_clock>{};

    this->completeStartTime = std::chrono::time_point<std::chrono::high_resolution_clock>{};
    this->completeEndTime = std::chrono::time_point<std::chrono::high_resolution_clock>{};

    this->application_durations.clear();
    this->initial_calculation_duration = std::chrono::duration<double, std::milli>{};
}

void Reporting::createReport(const std::string& preconditioner_name) {
    Configuration& config = Configuration::getInstance();
    std::filesystem::path folder = config.get_report_directory();

    //ensure existence of Report folder
    ensureFolder(folder);

    //ensure existence of preconditioner folder
    folder /= preconditioner_name;
    ensureFolder(folder);

    const std::filesystem::path base_path = folder;
    //report folder
    folder /= getNextReportNumber(base_path);
    ensureFolder(folder);


#if defined(NUMBER_CALCULATIONS_TRACKING)
    writeOperationFiles("creation", folder,
        this->initial_number_of_additions,this->initial_number_of_subtractions,
        this->initial_number_of_multiplications,this->initial_number_of_divisions);

    writeOperationFiles("application", folder,
        this->number_of_additions_list,this->number_of_subtractions_list,
        this->number_of_multiplications_list,this->number_of_divisions_list);
#else
    // Write application durations
    {
        std::ofstream file(folder / "application durations.txt");
        for (const auto& duration : this->application_durations) {
            file << duration.count() << '\n'; // write each duration in ms
        }
    }

    // Write initial calculation duration
    {
        std::ofstream file(folder / "initial calculation duration.txt");
        file << this->initial_calculation_duration.count(); // in milliseconds
    }

    // Write number of iterations
    {
        std::ofstream file(folder / "number of iterations.txt");
        file << this->number_of_iterations;
    }

    // Write number of entries of matrix A
    {
        std::ofstream file(folder / "initial number of entries.txt");
        file << this->number_A_entries;
    }

    // Write number of entries of preconditioner
    {
        std::ofstream file(folder / "preconditioner number of entries.txt");
        file << this->number_precon_entries;
    }

    // Write number of entries of preconditioner
    {
        std::ofstream file(folder / "matrix dimensions.txt");
        file << this->matrix_dimensions;
    }
    // Write amount of time needed to solve problem
    {
        std::ofstream file(folder / "complete calculation duration.txt");
        file << (this->completeEndTime - this->completeStartTime).count();
    }
#endif
    this->resetReport();
}

void Reporting::startCompleteTimer() {
    this->completeStartTime = std::chrono::high_resolution_clock::now();
}

void Reporting::stopCompleteTimer() {
    this->completeEndTime = std::chrono::high_resolution_clock::now();
}


