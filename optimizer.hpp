#ifndef OPTIMIZER_HPP
#define OPTIMIZER_HPP

#include "thermotable.hpp"
#include <random>
#include <thread>
#include <mutex>
#include <barrier>
#include <memory>

class Optimizer{
    int max_hp = 3;
    int min_gc = 8;
    int max_gc = 12;
    int seqlen = 20;
    double temp_c = 55;
    int num_primers = 0;
    int num_cpu = 1;
    std::string in_fname;
    std::string out_fname;
    std::string log_fname;

    std::random_device rd;
    std::mt19937 rng;

    Thermotable table;

    // Worker pool. num_cpu total workers = main thread (tid 0) +
    // (num_cpu - 1) background threads. Threads sit at start_bar between
    // rounds, drain `queue` while a round is active, then sync at end_bar.
    std::vector<std::thread> threads;
    std::mutex queue_mtx;
    std::vector<Primer> queue;
    int current_k = -1;

    std::vector<Primer> thread_best_primers;
    std::vector<Thermotable::CandidateEval> thread_best_evals;
    std::vector<double> thread_best_scores;
    std::vector<char> thread_found;  // bool, but vector<bool> is finicky

    std::unique_ptr<std::barrier<>> start_bar;
    std::unique_ptr<std::barrier<>> end_bar;
    bool kill_threads = false;

    void worker_loop(int tid);
    void worker_drain(int tid);
    void start_threads();
    void stop_threads();

    public:
    Optimizer() : rng(rd()){}
    Optimizer(int argc, char **argv) : Optimizer() {parse_args(argc, argv);}
    void parse_args(int argc, char **argv);

    std::string random_seq(int len);
    std::string random_valid_seq();
    bool check_homopolymer(const std::string& seq);
    bool check_gc(const std::string& seq);

    std::vector<Primer> gen_adjacent(const Primer& p);
    std::vector<Primer> gen_2hd(const Primer& p);
    std::vector<Primer> gen_3hd(const Primer& p);

    void run();
    void save();
};

#endif
