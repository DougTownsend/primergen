#ifndef THERMOTABLE_HPP
#define THERMOTABLE_HPP

#include <vector>
#include <string>
#include "thal.h"

class Primer{
    public:
    std::string f_str;
    std::string rc_str;

    Primer() = default;
    Primer(std::string f);
    void operator=(const std::string& f);
    static std::string rev_comp(std::string f);
};

class Thermodata{
    public:
    double dg = 0;
    double k = 0;
    Thermodata() = default;
    Thermodata(double g, bool dg_arg);
    void set_dg(double dg, double temp_c=55);
    void set_k(double k, double temp_c=55);
};

class Thermotable{
    int n_primers = 0;
    double temp_c = 55;
    thal_args thal_arg;

    public:
    std::vector<Primer> primers;
    // Lower-triangular: table[i][j] valid for 0 <= j <= i < 2*n_primers.
    // Index i in [0, n_primers)         => primers[i].f_str
    // Index i in [n_primers, 2*n_primers) => primers[i-n_primers].rc_str
    std::vector<std::vector<Thermodata>> table;
    // k_sums[k] = sum of Thermodata::k over the 4n-2 nonspec interactions
    // involving primer k (everything in row/col k and k+n except the spec cell).
    std::vector<double> k_sums;

    void set_temp(double t);
    void init();

    int n() const { return n_primers; }
    int nonspec_count() const { return 4 * n_primers - 2; }

    const std::string& seq_at(int i) const;
    const Thermodata& cell(int i, int j) const;  // symmetric access
    void compute_pair(const std::string& s1, const std::string& s2, Thermodata& out);

    double specific_dg(int k) const;
    double avg_nonspec_dg(int k) const;
    double score(int k) const;
    int worst_primer() const;
    double min_score() const;
    double avg_score() const;

    // Per-candidate scratch: new dgs of (cand.f, seq[j]) and (cand.rc, seq[j]).
    struct CandidateEval {
        std::vector<Thermodata> f_dgs;   // length 2n
        std::vector<Thermodata> rc_dgs;  // length 2n
        double score_k;
        double min_score;
    };

    CandidateEval evaluate_candidate(int k, const Primer& cand);
    void commit_candidate(int k, const Primer& cand, const CandidateEval& eval);

    // Recompute k_sums from scratch and compare to cached values.
    // Returns max |delta| across primers. Used to validate caching.
    double audit_k_sums() const;
};

#endif
