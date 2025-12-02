//
// Created by jonas on 21.05.2025.
//

#ifndef REPORTING_H
#define REPORTING_H
#include <chrono>
#include <ratio>


class Reporting {
private:
    std::chrono::time_point<std::chrono::high_resolution_clock> startTime ;
    std::chrono::time_point<std::chrono::high_resolution_clock> endTime ;

    std::chrono::time_point<std::chrono::high_resolution_clock> completeStartTime ;
    std::chrono::time_point<std::chrono::high_resolution_clock> completeEndTime ;

    std::vector<std::chrono::duration<double, std::milli>> application_durations;
    std::chrono::duration<double, std::milli> initial_calculation_duration{};

    //at the creation of the preconditioner
    unsigned long long initial_number_of_additions = 0;
    unsigned long long initial_number_of_subtractions = 0;
    unsigned long long initial_number_of_multiplications = 0;
    unsigned long long initial_number_of_divisions = 0;

    //at the application of the preconditioner
    unsigned long number_of_additions = 0;
    unsigned long number_of_subtractions = 0;
    unsigned long number_of_multiplications = 0;
    unsigned long number_of_divisions = 0;
    std::vector<unsigned long> number_of_additions_list;
    std::vector<unsigned long> number_of_subtractions_list;
    std::vector<unsigned long> number_of_multiplications_list;
    std::vector<unsigned long> number_of_divisions_list;



    //single tracked values
    unsigned long long number_of_iterations = 0;
    unsigned long long number_A_entries = 0;
    unsigned long long number_precon_entries = 0;
    unsigned long long matrix_dimensions = 0;

    Reporting() = default;

    void resetReport();

public:

    //Delete copy/move semantics
    Reporting(const Reporting&) = delete;
    Reporting(Reporting&&) = delete;
    Reporting& operator=(const Reporting&) = delete;
    Reporting& operator=(Reporting&&) = delete;

    static Reporting& getInstance();

    static void resetAllReports();

    void startTimer();

    void startCompleteTimer();

    void stopCompleteTimer();

    void applicationTimerStop();

    void creationTimerStop();

    void initialNumberReport(long add, long sub, long mul, long div);

    void applicationNumberReport(long add, long sub, long mul, long div);

    void finishNumbers(long numIter, long num_A_entries, long matrix_dimensions);

    void addPreconSize(long size);

    void createReport(const std::string& preconditioner_name);
};



#endif //REPORTING_H
