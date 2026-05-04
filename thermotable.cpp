#include "thermotable.hpp"
#include <math.h>
#include <stdint.h>
#include <algorithm>
#include <limits>


Primer::Primer(std::string f){
    f_str = f;
    rc_str = rev_comp(f);
}

void Primer::operator=(const std::string& f){
    f_str = f;
    rc_str = rev_comp(f);
}

std::string Primer::rev_comp(std::string f){
    std::string rc = f;
    std::reverse(rc.begin(), rc.end());
    for(size_t i = 0; i < rc.length(); i++){
        switch(rc[i]){
            case 'A': rc[i] = 'T'; break;
            case 'C': rc[i] = 'G'; break;
            case 'G': rc[i] = 'C'; break;
            case 'T': rc[i] = 'A'; break;
            default: break;
        }
    }
    return rc;
}


Thermodata::Thermodata(double g, bool dg_arg){
    if(dg_arg)
        set_dg(g);
    else
        set_k(g);
}

void Thermodata::set_dg(double dg, double temp_c){
    this->dg = dg;
    double temp_k = temp_c + 273.15;
    const double ideal_gas_constant = 1.98720425864083;
    k = exp(dg / (-ideal_gas_constant*temp_k));
}

void Thermodata::set_k(double k, double temp_c){
    this->k = k;
    double temp_k = temp_c + 273.15;
    const double ideal_gas_constant = 1.98720425864083;
    dg = log(k) * (-ideal_gas_constant*temp_k);
}


void Thermotable::set_temp(double t){
    temp_c = t;
    set_thal_default_args(&thal_arg);
    thal_arg.temp = temp_c + 273.15;
}

const std::string& Thermotable::seq_at(int i) const {
    if(i < n_primers) return primers[i].f_str;
    return primers[i - n_primers].rc_str;
}

const Thermodata& Thermotable::cell(int i, int j) const {
    if(i >= j) return table[i][j];
    return table[j][i];
}

void Thermotable::compute_pair(const std::string& s1, const std::string& s2, Thermodata& out){
    thal_results r;
    thal((const unsigned char*)s1.c_str(), (const unsigned char*)s2.c_str(),
         &thal_arg, THL_FAST, &r);
    out.set_dg(r.dg, temp_c);
}

void Thermotable::init(){
    n_primers = (int)primers.size();
    if(thal_arg.temp == 0) set_temp(temp_c);

    table.assign(2 * n_primers, {});
    for(int i = 0; i < 2 * n_primers; i++){
        table[i].assign(i + 1, Thermodata());
    }

    for(int i = 0; i < 2 * n_primers; i++){
        const std::string& s1 = seq_at(i);
        for(int j = 0; j <= i; j++){
            const std::string& s2 = seq_at(j);
            compute_pair(s1, s2, table[i][j]);
        }
    }

    k_sums.assign(n_primers, 0.0);
    for(int k = 0; k < n_primers; k++){
        double sum = 0.0;
        // Walk every cell in row/col k and row/col k+n exactly once,
        // skipping the spec cell (k+n, k).
        // Row k: (k, j) for j=0..k.
        for(int j = 0; j <= k; j++) sum += table[k][j].k;
        // Col k below row k: (i, k) for i=k+1..2n-1, except spec (k+n, k).
        for(int i = k + 1; i < 2 * n_primers; i++){
            if(i == k + n_primers) continue;
            sum += table[i][k].k;
        }
        // Row k+n: (k+n, j) for j=0..k+n, except spec (k+n, k) and except j=k
        // already-counted-in-col-k? No, col k went down rows i>k+n includes none
        // here. We just skip j=k (spec).
        for(int j = 0; j <= k + n_primers; j++){
            if(j == k) continue;  // spec
            sum += table[k + n_primers][j].k;
        }
        // Col k+n below row k+n: (i, k+n) for i=k+n+1..2n-1.
        for(int i = k + n_primers + 1; i < 2 * n_primers; i++){
            sum += table[i][k + n_primers].k;
        }
        k_sums[k] = sum;
    }
}

double Thermotable::specific_dg(int k) const {
    return table[k + n_primers][k].dg;
}

double Thermotable::avg_nonspec_dg(int k) const {
    double avg_k = k_sums[k] / nonspec_count();
    Thermodata t;
    t.set_k(avg_k, temp_c);
    return t.dg;
}

double Thermotable::score(int k) const {
    return avg_nonspec_dg(k) - specific_dg(k);
}

int Thermotable::worst_primer() const {
    int worst = 0;
    double worst_score = std::numeric_limits<double>::infinity();
    for(int k = 0; k < n_primers; k++){
        double s = score(k);
        if(s < worst_score){
            worst_score = s;
            worst = k;
        }
    }
    return worst;
}

double Thermotable::min_score() const {
    double m = std::numeric_limits<double>::infinity();
    for(int k = 0; k < n_primers; k++){
        double s = score(k);
        if(s < m) m = s;
    }
    return m;
}

double Thermotable::avg_score() const {
    double sum = 0;
    for(int k = 0; k < n_primers; k++) sum += score(k);
    return sum / n_primers;
}

// --- Indexing helpers for evaluate_candidate / commit_candidate ----------
//
// When primer at index k is replaced by `cand`, the affected cells in the
// 2n x 2n symmetric matrix are everything in row/col k and row/col k+n.
// We compute new dgs as two length-2n arrays:
//   f_dgs[j] = thal(cand.f, seq[j])    (j=k → self f-f, j=k+n → spec)
//   rc_dgs[j] = thal(cand.rc, seq[j])  (j=k → spec, j=k+n → self rc-rc)
//
// Mapping back to table cells (i, j) with i >= j after swap:
//   - cells in row/col k:    pair (cand.f, seq[other]) → f_dgs[other]
//   - cells in row/col k+n:  pair (cand.rc, seq[other]) → rc_dgs[other]
//   - cell (k+n, k):         spec → f_dgs[k+n] (== rc_dgs[k])
//
// For nonspec sum of primer k under the swap:
//   sum_{j != k+n} f_dgs[j].k  +  sum_{j != k} rc_dgs[j].k
//   = (4n-2) terms, including self-f-f at j=k and self-rc-rc at j=k+n.
//
// For another primer p (p != k), only 4 of its nonspec contributions change:
//   - (seq[p], seq[k])     → (cand.f, seq[p])  → f_dgs[p]
//   - (seq[p], seq[k+n])   → (cand.rc, seq[p]) → rc_dgs[p]
//   - (seq[p+n], seq[k])   → (cand.f, seq[p+n])  → f_dgs[p+n]
//   - (seq[p+n], seq[k+n]) → (cand.rc, seq[p+n]) → rc_dgs[p+n]

Thermotable::CandidateEval Thermotable::evaluate_candidate(int k, const Primer& cand){
    CandidateEval ev;
    ev.f_dgs.assign(2 * n_primers, Thermodata());
    ev.rc_dgs.assign(2 * n_primers, Thermodata());

    Thermodata spec;
    compute_pair(cand.f_str, cand.rc_str, spec);

    for(int j = 0; j < 2 * n_primers; j++){
        if(j == k){
            // (cand.f, seq[k]) — but seq[k] becomes cand.f after swap, so self f-f.
            compute_pair(cand.f_str, cand.f_str, ev.f_dgs[j]);
            ev.rc_dgs[j] = spec;  // (cand.rc, cand.f) = spec
        } else if(j == k + n_primers){
            ev.f_dgs[j] = spec;   // (cand.f, cand.rc) = spec
            // self rc-rc
            compute_pair(cand.rc_str, cand.rc_str, ev.rc_dgs[j]);
        } else {
            const std::string& other = seq_at(j);
            compute_pair(cand.f_str, other, ev.f_dgs[j]);
            compute_pair(cand.rc_str, other, ev.rc_dgs[j]);
        }
    }

    // Score for primer k under the swap.
    double sum_k = 0;
    for(int j = 0; j < 2 * n_primers; j++){
        if(j != k + n_primers) sum_k += ev.f_dgs[j].k;
        if(j != k)             sum_k += ev.rc_dgs[j].k;
    }
    double avg_k_eq = sum_k / nonspec_count();
    Thermodata avg_td;
    avg_td.set_k(avg_k_eq, temp_c);
    ev.score_k = avg_td.dg - spec.dg;

    // Min score across all primers under the hypothetical swap.
    double m = ev.score_k;
    for(int p = 0; p < n_primers; p++){
        if(p == k) continue;
        // Old k-contributions from primer p's interactions with primer k:
        double old_contrib =
            cell(p,         k).k +
            cell(p,         k + n_primers).k +
            cell(p + n_primers, k).k +
            cell(p + n_primers, k + n_primers).k;
        double new_contrib =
            ev.f_dgs[p].k +
            ev.rc_dgs[p].k +
            ev.f_dgs[p + n_primers].k +
            ev.rc_dgs[p + n_primers].k;
        double new_k_sum_p = k_sums[p] - old_contrib + new_contrib;
        double avg_p_eq = new_k_sum_p / nonspec_count();
        Thermodata td;
        td.set_k(avg_p_eq, temp_c);
        double s = td.dg - specific_dg(p);
        if(s < m) m = s;
    }
    ev.min_score = m;
    return ev;
}

void Thermotable::commit_candidate(int k, const Primer& cand, const CandidateEval& eval){
    // Update other primers' k_sums first (still using OLD k contributions to
    // primer k, which we read from the existing table).
    for(int p = 0; p < n_primers; p++){
        if(p == k) continue;
        double old_contrib =
            cell(p,             k).k +
            cell(p,             k + n_primers).k +
            cell(p + n_primers, k).k +
            cell(p + n_primers, k + n_primers).k;
        double new_contrib =
            eval.f_dgs[p].k +
            eval.rc_dgs[p].k +
            eval.f_dgs[p + n_primers].k +
            eval.rc_dgs[p + n_primers].k;
        k_sums[p] += new_contrib - old_contrib;
    }

    // Patch the table: row/col k and row/col k+n. The cell (a, b) holds the
    // pairwise dg of (seq_at(a), seq_at(b)). After swap, every cell whose
    // row OR col is k or k+n involves cand.f or cand.rc:
    //   row=k or col=k:     one side is cand.f, other side is seq_at(other)
    //                       → value comes from f_dgs[other]
    //   row=k+n or col=k+n: one side is cand.rc, other side is seq_at(other)
    //                       → value comes from rc_dgs[other]
    // The cells (k+n, k) and (k, k+n) involve both cand strings → spec, which
    // f_dgs[k+n] and rc_dgs[k] both already store as `spec`.
    for(int j = 0; j <= k; j++)                          table[k][j]             = eval.f_dgs[j];
    for(int i = k + 1; i < 2 * n_primers; i++)           table[i][k]             = eval.f_dgs[i];
    for(int j = 0; j <= k + n_primers; j++)              table[k + n_primers][j] = eval.rc_dgs[j];
    for(int i = k + n_primers + 1; i < 2 * n_primers; i++) table[i][k + n_primers] = eval.rc_dgs[i];

    // Recompute k_sums[k] from scratch from the updated table.
    double sum = 0.0;
    for(int j = 0; j <= k; j++) sum += table[k][j].k;
    for(int i = k + 1; i < 2 * n_primers; i++){
        if(i == k + n_primers) continue;
        sum += table[i][k].k;
    }
    for(int j = 0; j <= k + n_primers; j++){
        if(j == k) continue;
        sum += table[k + n_primers][j].k;
    }
    for(int i = k + n_primers + 1; i < 2 * n_primers; i++){
        sum += table[i][k + n_primers].k;
    }
    k_sums[k] = sum;

    primers[k] = cand;
}

double Thermotable::audit_k_sums() const {
    double max_delta = 0;
    for(int k = 0; k < n_primers; k++){
        double sum = 0.0;
        for(int j = 0; j <= k; j++) sum += table[k][j].k;
        for(int i = k + 1; i < 2 * n_primers; i++){
            if(i == k + n_primers) continue;
            sum += table[i][k].k;
        }
        for(int j = 0; j <= k + n_primers; j++){
            if(j == k) continue;
            sum += table[k + n_primers][j].k;
        }
        for(int i = k + n_primers + 1; i < 2 * n_primers; i++){
            sum += table[i][k + n_primers].k;
        }
        double d = std::abs(sum - k_sums[k]);
        if(d > max_delta) max_delta = d;
    }
    return max_delta;
}
