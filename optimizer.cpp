#include "optimizer.hpp"
#include <sstream>
#include <iostream>
#include <fstream>
#include <time.h>
#include <stdio.h>
#include <array>
#include <limits>
#include <utility>
#include <unistd.h>
#include <stdlib.h>

std::string Optimizer::random_seq(int len){
    std::string seq = "";
    char bases[] = {'A', 'C', 'G', 'T'};
    for (int i = 0; i < len; i++){
        seq = seq + bases[rng() % 4];
    }
    return seq;
}

std::string Optimizer::random_valid_seq(){
    std::string s;
    do{
        s = random_seq(seqlen);
    }while(!check_homopolymer(s) || !check_gc(s));
    return s;
}

bool Optimizer::check_homopolymer(const std::string& seq){
    char last = '\0';
    int count = 1;
    for(auto &c : seq){
        if(c == last){
            count++;
            if (count > max_hp){
                return false;
            }
        } else {
            count = 1;
        }
        last = c;
    }
    return true;
}

bool Optimizer::check_gc(const std::string& seq){
    int count = 0;
    for(auto &c : seq){
        if (c == 'C' || c == 'G'){
            count++;
        }
    }
    if(count < min_gc || count > max_gc) return false;
    else return true;
}

std::vector<Primer> Optimizer::gen_adjacent(const Primer& p){
    std::array<char, 4> bases = {'A', 'C', 'G', 'T'};
    std::vector<Primer> ret;
    ret.push_back(p);
    for(size_t i = 0; i < p.f_str.length(); i++){
        int old_base = 0;
        for (int j = 0; j < 4; j++){
            if(p.f_str[i] == bases[j]){ old_base = j; break; }
        }
        for(int j = 1; j < 4; j++){
            std::string f = p.f_str;
            f[i] = bases[(old_base+j)%4];
            if(!check_gc(f) || !check_homopolymer(f)) continue;
            ret.push_back(Primer(f));
        }
    }
    return ret;
}

std::vector<Primer> Optimizer::gen_2hd(const Primer& p){
    std::array<char, 4> bases = {'A', 'C', 'G', 'T'};
    std::vector<Primer> ret;
    ret.push_back(p);
    for(size_t i = 1; i < p.f_str.length(); i++){
        int old_i = 0;
        for(int kk = 0; kk < 4; kk++) if(p.f_str[i] == bases[kk]){ old_i = kk; break; }
        for(size_t j = 0; j < i; j++){
            int old_j = 0;
            for(int kk = 0; kk < 4; kk++) if(p.f_str[j] == bases[kk]){ old_j = kk; break; }
            for(int ii = 1; ii < 4; ii++){
                for(int jj = 1; jj < 4; jj++){
                    std::string f = p.f_str;
                    f[i] = bases[(old_i+ii)%4];
                    f[j] = bases[(old_j+jj)%4];
                    if(!check_gc(f) || !check_homopolymer(f)) continue;
                    ret.push_back(Primer(f));
                }
            }
        }
    }
    return ret;
}

std::vector<Primer> Optimizer::gen_3hd(const Primer& p){
    std::array<char, 4> bases = {'A', 'C', 'G', 'T'};
    std::vector<Primer> ret;
    ret.push_back(p);
    for(size_t i = 2; i < p.f_str.length(); i++){
        int old_i = 0;
        for(int kk = 0; kk < 4; kk++) if(p.f_str[i] == bases[kk]){ old_i = kk; break; }
        for(size_t j = 1; j < i; j++){
            int old_j = 0;
            for(int kk = 0; kk < 4; kk++) if(p.f_str[j] == bases[kk]){ old_j = kk; break; }
            for(size_t l = 0; l < j; l++){
                int old_l = 0;
                for(int kk = 0; kk < 4; kk++) if(p.f_str[l] == bases[kk]){ old_l = kk; break; }
                for(int ii = 1; ii < 4; ii++){
                    for(int jj = 1; jj < 4; jj++){
                        for(int ll = 1; ll < 4; ll++){
                            std::string f = p.f_str;
                            f[i] = bases[(old_i+ii)%4];
                            f[j] = bases[(old_j+jj)%4];
                            f[l] = bases[(old_l+ll)%4];
                            if(!check_gc(f) || !check_homopolymer(f)) continue;
                            ret.push_back(Primer(f));
                        }
                    }
                }
            }
        }
    }
    return ret;
}

void Optimizer::parse_args(int argc, char **argv){
    int start_time = (int)time(NULL);
    in_fname = "";

    std::vector<std::string> args;
    for(int i = 1; i < argc; i++){
        args.push_back(argv[i]);
    }

    for(int i = 0; i < argc-1; i++){
        if(args[i][0] != '-') continue;
        if(args[i] == "-n" || args[i] == "--num-primers"){
            num_primers = std::stoi(args[i+1]);
        } else if(args[i] == "-c" || args[i] == "--cpus"){
            num_cpu = std::stoi(args[i+1]);
        } else if(args[i] == "-l" || args[i] == "--length"){
            seqlen = std::stoi(args[i+1]);
        } else if(args[i] == "-t" || args[i] == "--temp-c"){
            temp_c = std::stod(args[i+1]);
        } else if(args[i] == "-i"){
            in_fname = args[i+1];
        } else if(args[i] == "-o"){
            out_fname = args[i+1];
        } else if(args[i] == "-f"){
            log_fname = args[i+1];
        }
        else {
            std::cout << "Usage: ./primergen -n 100\n";
            exit(1);
        }
    }

    // Disambiguate concurrent jobs that start within the same second.
    // Prefer LSF job id when present (unique cluster-wide); fall back to PID.
    std::string tag;
    {
        std::ostringstream tag_oss;
        const char* job_id = getenv("LSB_JOBID");
        const char* arr_idx = getenv("LSB_JOBINDEX");
        tag_oss << start_time << "_";
        if(job_id){
            tag_oss << "j" << job_id;
            if(arr_idx && std::string(arr_idx) != "0") tag_oss << "." << arr_idx;
        } else {
            tag_oss << "p" << getpid();
        }
        tag = tag_oss.str();
    }

    std::ostringstream oss;
    if(out_fname.empty()){
        oss << "primers_" << num_primers << "p_" << num_cpu << "cpu_" << tag << ".csv";
        out_fname = oss.str();
        oss.str("");
    }
    if(log_fname.empty()){
        oss << "log_" << num_primers << "p_" << num_cpu << "cpu_" << tag << ".csv";
        log_fname = oss.str();
        oss.str("");
    }

    if(in_fname == ""){
        for(int i = 0; i < num_primers; i++){
            std::string seq = random_valid_seq();
            table.primers.push_back(Primer(seq));
        }
    } else {
        FILE *infile = fopen(in_fname.c_str(), "r");
        char *seq_cstr = new char[seqlen + 1];
        while(fscanf(infile, "%[ACGT]%*[^\n]\n", seq_cstr) != EOF){
            std::string seq(seq_cstr);
            table.primers.push_back(Primer(seq));
        }
        delete[] seq_cstr;
        fclose(infile);
        num_primers = (int)table.primers.size();
    }
}

void Optimizer::save(){
    std::ofstream f(out_fname);
    f << table.min_score() << "," << table.avg_score() << "\n";
    for(auto& p : table.primers){
        f << p.f_str << "," << p.rc_str << "\n";
    }
}

void Optimizer::worker_drain(int tid){
    while(true){
        Primer cand;
        {
            std::lock_guard<std::mutex> g(queue_mtx);
            if(queue.empty()) return;
            cand = queue.back();
            queue.pop_back();
        }
        if(cand.f_str == table.primers[current_k].f_str) continue;
        auto eval = table.evaluate_candidate(current_k, cand);
        if(eval.score_k > thread_best_scores[tid]){
            thread_best_scores[tid] = eval.score_k;
            thread_best_primers[tid] = cand;
            thread_best_evals[tid]   = std::move(eval);
            thread_found[tid] = 1;
        }
    }
}

void Optimizer::worker_loop(int tid){
    while(true){
        start_bar->arrive_and_wait();
        if(kill_threads) return;
        worker_drain(tid);
        end_bar->arrive_and_wait();
    }
}

void Optimizer::start_threads(){
    if(num_cpu < 1) num_cpu = 1;
    thread_best_primers.assign(num_cpu, Primer());
    thread_best_evals.assign(num_cpu, Thermotable::CandidateEval());
    thread_best_scores.assign(num_cpu, 0.0);
    thread_found.assign(num_cpu, 0);

    start_bar = std::make_unique<std::barrier<>>(num_cpu);
    end_bar   = std::make_unique<std::barrier<>>(num_cpu);
    kill_threads = false;
    for(int i = 1; i < num_cpu; i++){
        threads.emplace_back([this, i]{ worker_loop(i); });
    }
}

void Optimizer::stop_threads(){
    if(threads.empty()) return;
    kill_threads = true;
    // Workers are parked at start_bar; release them so they observe the flag.
    start_bar->arrive_and_wait();
    for(auto& t : threads) t.join();
    threads.clear();
}

void Optimizer::run(){
    table.set_temp(temp_c);
    table.init();
    start_threads();

    int start_time = (int)time(NULL);
    std::ofstream log(log_fname);
    log << "elapsed_s,min_score,avg_score\n";

    double best_min = -std::numeric_limits<double>::infinity();
    int max_hd = 1;

    while(max_hd <= 3){
        bool improved_pass = false;

        for(int k = 0; k < num_primers; k++){
            double cur_score = table.score(k);

            log << (time(NULL) - start_time) << ","
                << table.min_score() << ","
                << table.avg_score() << "\n" << std::flush;

            if(table.min_score() > best_min){
                best_min = table.min_score();
                save();
            }

            Primer best_cand;
            Thermotable::CandidateEval best_eval;
            bool found = false;
            double best_score_k = cur_score;

            for(int hd = 1; hd <= max_hd; hd++){
                std::vector<Primer> candidates;
                if(hd == 1)      candidates = gen_adjacent(table.primers[k]);
                else if(hd == 2) candidates = gen_2hd(table.primers[k]);
                else             candidates = gen_3hd(table.primers[k]);

                // Set up the round: queue, current_k, per-thread state.
                current_k = k;
                queue = std::move(candidates);
                for(int t = 0; t < num_cpu; t++){
                    thread_best_scores[t] = cur_score;
                    thread_found[t] = 0;
                }

                // Release workers, do our share, sync.
                start_bar->arrive_and_wait();
                worker_drain(0);
                end_bar->arrive_and_wait();

                // Aggregate per-thread bests.
                for(int t = 0; t < num_cpu; t++){
                    if(thread_found[t] && thread_best_scores[t] > best_score_k){
                        best_score_k = thread_best_scores[t];
                        best_cand = thread_best_primers[t];
                        best_eval = std::move(thread_best_evals[t]);
                        found = true;
                    }
                }
                if(found) break;
            }

            std::cout << "k=" << k << " score: " << cur_score;
            if(found) std::cout << " -> " << best_score_k;
            else      std::cout << " (no swap)";
            std::cout << " min=" << table.min_score()
                      << " avg=" << table.avg_score()
                      << " max_hd=" << max_hd << "\n" << std::flush;

            if(found){
                table.commit_candidate(k, best_cand, best_eval);
                improved_pass = true;
                double delta = table.audit_k_sums();
                if(delta > 1e-6){
                    std::cerr << "AUDIT FAIL: k_sum drift=" << delta << "\n";
                }
            }
        }

        if(!improved_pass){
            max_hd++;
            if(max_hd <= 3){
                std::cout << "no improvement at full pass; expanding to max_hd="
                          << max_hd << "\n";
            }
        }
    }

    std::cout << "converged\n";
    save();
    stop_threads();
}
