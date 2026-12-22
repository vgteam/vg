#include "deconstructor.hpp"
#include "traversal_finder.hpp"
#include <gbwtgraph/gbwtgraph.h>
#include "traversal_clusters.hpp"

#include <cstdio>

//#define debug

using namespace std;


namespace vg {
Deconstructor::Deconstructor() : vcf_writer("") {
}
Deconstructor::~Deconstructor(){
}

/**
 * Takes in a vector of snarltraversals, an index of the ref path among them, a
 * vector of flags for traversals to actually use, the character before all the
 * traversals, and a flag for whether the start should be used (???).
 *
 * Returns a vector where entires are which allele number a traversal in travs
 * ought to become in the VCF. If a traversal is flagged off, it gets a -1.
 */
vector<int> Deconstructor::get_alleles(vcflib::Variant& v,
                                       const vector<Traversal>& travs,
                                       const vector<pair<step_handle_t, step_handle_t>>& trav_steps,
                                       int ref_path_idx,
                                       const vector<vector<int>>& trav_clusters,
                                       char prev_char, bool use_start) const {

    assert(ref_path_idx >=0 && ref_path_idx < travs.size());

    // map strings to allele numbers (and their traversal)
    // (we are using the traversal finder in such a way that duplicate alleles can get returned
    // in order to be able to preserve the path names)
    map<string, pair<int, int>> allele_idx;
    size_t cur_alt = 1;

    // go from traversals number (offset in travs) to allele number
    vector<int> trav_to_allele(travs.size());

    // A star allele is a haplotype genotyped in the parent snarl that does not pass through this
    // one.  It is an EMPTY traversal (sole producer: add_star_traversals in traversal_clusters.cpp)
    // spelled "*" in VCF.  That spelling is a MARKER, not sequence -- every test below asks the
    // traversal, never the string.
    auto is_star_trav = [](const Traversal& trav) { return trav.empty(); };

    // compute the allele as a string
    auto trav_to_string = [&](const Traversal& trav) {
        string allele;
        // hack to support star alleles
        if (is_star_trav(trav)) {
            allele = "*";
        } else {
            // we skip the snarl endpoints
            for (int j = 1; j < trav.size() - 1; ++j) {
                allele += toUppercase(graph->get_sequence(trav[j]));
            }
        }
        return allele;
    };

    // set the reference allele.  The reference traversal comes from PathTraversalFinder, which
    // always emits both snarl endpoints, so it is never empty; stars are appended later by
    // add_star_traversals.  Fail loudly rather than putting "*" -- or its revcomp -- in REF.
    assert(!is_star_trav(travs.at(ref_path_idx)));
    string ref_allele = trav_to_string(travs.at(ref_path_idx));
    allele_idx[ref_allele] = make_pair(0, ref_path_idx);
    trav_to_allele[ref_path_idx] = 0;
    bool substitution = true;
        
    // set the other alleles (they can end up as 0 alleles too if their strings match the reference)
    // note that we have one (unique) allele per cluster, so we take advantage of that here
    for (const vector<int>& cluster : trav_clusters) {
        const Traversal& cluster_trav = travs[cluster.front()];
        string allele = trav_to_string(cluster_trav);
        bool allele_is_star = is_star_trav(cluster_trav);
        for (const int& i : cluster) {
            if (i != ref_path_idx) {
                auto ai_it = allele_idx.find(allele);
                if (ai_it == allele_idx.end()) {
                    // star traversals are always singleton clusters (add_star_traversals in
                    // traversal_clusters.cpp pushes {travs.size() - 1}), which is what lets the
                    // emission loop below re-derive star-ness from the stored member index i
                    // rather than from cluster.front()
                    assert(!allele_is_star || cluster.size() == 1);
                    // make a new allele for this string
                    allele_idx[allele] = make_pair(cur_alt, i);
                    trav_to_allele.at(i) = cur_alt;
                    ++cur_alt;
                    if (!allele_is_star) {
                        // a star carries no sequence: it is neither the reference's length nor a
                        // different one, so it must not decide whether this site needs an anchor base
                        substitution = substitution && allele.size() == ref_allele.size();
                    }
                } else {
                    // allele string has been seen, map this traversal to it
                    trav_to_allele.at(i) = ai_it->second.first;
                }
            } else {
                trav_to_allele.at(i) = -1; // HACK! negative allele indexes are ignored
            }
        }
    }

    // An empty reference allele has no anchor base of its own, so the record must be written in
    // padded (indel) form.  Before stars were excluded from the fold above, a star's length-1 "*"
    // happened to force that; without this guard a star-only site would leave REF empty and vcflib
    // silently rewrites "" to ".".  This restores the pre-fix behaviour at such sites, so it adds
    // no new exposure to the assert(v.position >= 2) below.
    if (ref_allele.empty() && allele_idx.size() > 1) {
        substitution = false;
    }

    // fill in the variant
    v.alleles.resize(allele_idx.size());
    assert(allele_idx.size() > 0);
    v.alt.resize(allele_idx.size() - 1);

    // if we should flip the traversals
    bool reversed = !use_start;
    //if (reversed) {
    //    cerr << "it's reversed!!!" << endl;
    //}

    // we're going to go through the allele traversals
    // for each, we should find the set of supporting paths
    // we will use them to untangle the reference positions
    // using the same context mapping typically used for record positions
    // AP field (allele positions)
    // same pattern as AT except the steps are listed [>|<][id]_[start]_[end]+
    // id is the node id and start/end give the 1-based, half-open reference coordinates of the node
    // we establish these by making a reference context per node in the reference allele through the site
    // for each step where the reference touches the node more than once
    // (in cases where it's only once, this is trivial)
    // then we compare each reference matching step inside
    // (todo: this should be done only for top level bubbles)

    vector<int> allele_idx_unfolded(allele_idx.size());
    for (auto& ai_pair : allele_idx) {
        int allele_no = ai_pair.second.first;
        int allele_trav_no = ai_pair.second.second;
        allele_idx_unfolded[allele_no] = allele_trav_no;
    }

    // record the alleles in the VCF record
    for (auto ai_pair : allele_idx) {
        string allele_string = ai_pair.first;
        int allele_no = ai_pair.second.first;
        int allele_trav_no = ai_pair.second.second;
        // the star is a marker, not sequence: complement['*'] is 'N' (src/utility.cpp) and htslib
        // only recognizes an overlapping-deletion ALT when the field is exactly "*", so both
        // transforms below would corrupt it ("N", "AN", "A*")
        if (!is_star_trav(travs.at(allele_trav_no))) {
            if (reversed) {
                reverse_complement_in_place(allele_string);
            }
            if (!substitution) {
                allele_string = string(1, prev_char) + allele_string;
            }
        }
        v.alleles[allele_no] = allele_string;
        if (allele_no > 0) {
            v.alt[allele_no - 1] = allele_string;
        } else {
            v.ref = allele_string;
        }
    }

    if (untangle_allele_traversals) {

        // set up for reference position context mapping across allele traversals
        path_handle_t ref_path = graph->get_path_handle_of_step(trav_steps.at(ref_path_idx).first);
        unordered_map<nid_t, vector<pair<uint64_t, dac_vector<>>>> ref_dup_nodes;
        unordered_map<nid_t, nid_t> ref_simple_pos;
        {
            auto& trav = travs.at(ref_path_idx);
            for (size_t i = 0; i < trav.size(); ++i) {
                size_t j = !reversed ? i : trav.size() - 1 - i;
                const handle_t& handle = trav[j];
                nid_t node_id = graph->get_id(handle);
                if (ref_simple_pos.find(node_id) != ref_simple_pos.end()) continue;
                if (ref_dup_nodes.find(node_id) != ref_dup_nodes.end()) continue;
                handle_t h = graph->get_handle(node_id);
                // count reference occurrences on node
                step_handle_t ref_step;
                uint64_t ref_step_count = 0;
                graph->for_each_step_on_handle(
                    h, [&](const step_handle_t& step) {
                        auto p = graph->get_path_handle_of_step(step);
                        if (p == ref_path) {
                            ++ref_step_count;
                            ref_step = step;
                        }
                    });
                if (ref_step_count > 1) {
                    //ref_dup_nodes[node_id] = make_pair(ref_context);
                    ref_dup_nodes[node_id] = {};
                    auto& contexts = ref_dup_nodes[node_id];
                    //vector<pair<uint64_t, vector<nid_t>>> contexts;
                    graph->for_each_step_on_handle(
                        h, [&](const step_handle_t& step) {
                            auto p = graph->get_path_handle_of_step(step);
                            if (p == ref_path) {
                                contexts.emplace_back();
                                auto& c = contexts.back();
                                c.first = graph->get_position_of_step(step);
                                c.second = get_context(step, step);
                            }
                        });
                    //
                } else if (ref_step_count == 1) {
                    auto pos = graph->get_position_of_step(ref_step) + 1;
                    auto len = graph->get_length(graph->get_handle_of_step(ref_step));
                    ref_simple_pos[node_id] = pos;
                }
            }
        }

        // set up the UT field for our reference-relative traversal position untangling
        auto& ut_field = v.info["UT"];
        ut_field.resize(allele_idx.size());

#pragma omp parallel for schedule(dynamic,1)
        for (size_t i = 0; i < allele_idx_unfolded.size(); i++) {
            int allele_no = i;
            int allele_trav_no = allele_idx_unfolded[i];
            auto start_step = trav_steps.at(allele_trav_no).first;
            auto end_step = trav_steps.at(allele_trav_no).second;
            auto start_pos = graph->get_position_of_step(start_step);
            auto end_pos = graph->get_position_of_step(end_step);
            bool flip_path = start_pos > end_pos;
            if (flip_path) {
                std::swap(start_step, end_step);
            }
            path_handle_t path = graph->get_path_handle_of_step(start_step);
            std::vector<step_handle_t> steps;
            for (auto s = start_step; ;
                 s = graph->get_next_step(s)) {
                steps.push_back(s);
                if (s == end_step) break;
                if (!graph->has_next_step(s)) break;
            }
            if (steps.front() != start_step || steps.back() != end_step) {
                //cerr << "warning!" << endl;
                // something went wrong
                ut_field[allele_no] = ".";
                continue;
            }
            if (flip_path) {
                std::reverse(steps.begin(), steps.end());
            }
            // update the traversal info
            stringstream trav_pos_info;
            //string& trav_pos_info = ut_field[allele_no];
            for (auto& step : steps) {
                handle_t h = graph->get_handle_of_step(step);
                nid_t node_id = graph->get_id(h);
                bool step_rev = graph->get_is_reverse(h) != reversed;
                trav_pos_info << (reversed ? "<" : ">") << node_id << "_";
                if (allele_no == 0) { // special case the reference allele
                    auto pos = graph->get_position_of_step(step) + 1;
                    auto len = graph->get_length(graph->get_handle_of_step(step));
                    trav_pos_info << pos << "_" << pos+len;
                } else { // for non-reference alleles
                    auto f = ref_simple_pos.find(node_id);
                    if (f != ref_simple_pos.end()) {
                        // we have a single reference position at this node
                        auto pstart = f->second + 1;
                        auto pend = pstart + graph->get_length(h);
                        trav_pos_info << pstart << "_" << pend;
                    } else {
                        auto d = ref_dup_nodes.find(node_id);
                        if (d == ref_dup_nodes.end()) {
                            // no reference position at this node
                            trav_pos_info << "._.";
                        } else {
                            // multiple reference positions at this node
                            // compare the reference contexts of each step to our
                            // path context to determine reference position assignment
                            // ... first we get our path's context
                            auto path_context = get_context(step, step);
                            auto& ref_contexts = d->second;
                            //cerr << "path context size " << path_context.size() << endl;
                            // check vs. the contexts
                            double best_jaccard = -1;
                            uint64_t best_pos = 0;
                            for (auto& c : ref_contexts) {
                                auto& ref_context = c.second;
                                auto& ref_pos = c.first;
                                double j = jaccard_coefficient(ref_context, path_context);
                                if (j > best_jaccard) {
                                    best_jaccard = j;
                                    best_pos = ref_pos;
                                }
                            }
                            trav_pos_info << best_pos+1 << "_" << best_pos+1+graph->get_length(h);
                        }
                    }
                }
            }
            // save the untangled traversal field
            ut_field[allele_no] = trav_pos_info.str();
        }
    } else {
        // init the traversal info
        v.info["AT"].resize(allele_idx.size());
        for (auto ai_pair : allele_idx) {
            string allele_string = ai_pair.first;
            int allele_no = ai_pair.second.first;
            int allele_trav_no = ai_pair.second.second;
            // update the traversal info
            add_allele_path_to_info(v, allele_no, visits_of(*graph, travs[allele_trav_no]), reversed,
                                    vcf_writer.translation());
        }
    }

    // shift our variant back if it's an indel
    if (!substitution) {
        assert(v.position >= 2);
        --v.position;
    }

    v.updateAlleleIndexes();

    return trav_to_allele;
}

void Deconstructor::get_genotypes(vcflib::Variant& v, const vector<string>& names,
                                  const vector<int>& trav_to_allele,
                                  const vector<pair<double, int64_t>>& trav_to_cluster_info) const {  
    assert(names.size() == trav_to_allele.size());
    // set up our variant fields
    v.format.push_back("GT");
    if (show_path_info && !gbwt_sample_to_phase_range.empty()) {
        v.format.push_back("PI");
    }
    if (this->cluster_threshold < 1.0) {
        v.format.push_back("TS");
        v.format.push_back("TL");
    }
    
    // get a list of traversals for every vcf sample
    // (this will be 1:1 unless we're using the path_to_sample name map)
    map<string, vector<int> > sample_to_traversals;
    // phasing information from the gbwt where applicable
    vector<int> gbwt_phases(trav_to_allele.size(), -1);
    for (int i = 0; i < names.size(); ++i) {
        PathNameInfo name_info = get_path_name_info(names[i]);
        string sample_name = std::move(name_info.sample_name);
        // for backward compatibility
        if (sample_name.empty()) {
            sample_name = names[i];
        }
        auto phase = name_info.haplotype;
        if (!sample_name.empty() && phase == PathMetadata::NO_HAPLOTYPE) {
            // THis probably won't fit in an int. Use 0 instead.
            phase = 0;
        }
        gbwt_phases[i] = (int)phase;
        // is_other_reference_view() drops these paths per-path from the header scan, but
        // sample identity is per-sample: when only one contig's gref reference is
        // selected, the base sample survives via its other contigs, and this traversal
        // would be re-attached to it and inflate AC/AF/AN/NS.
        if (sample_names.count(sample_name) && !name_info.other_reference_view) {
            sample_to_traversals[sample_name].push_back(i);
        }
    }

    // write out the genotype for each sample
    // if we're mapping a vg path name to its prefix for the sample name, we stick some information about the full
    // path name in the PI part of format
    set<string> conflicts;
    for (const auto& sample_name : sample_names) {
        if (sample_to_traversals.count(sample_name)) {
            const vector<int>& travs = sample_to_traversals[sample_name];
            assert(!travs.empty());
            vector<int> chosen_travs;
            bool conflict;
            std::tie(chosen_travs, conflict) = choose_traversals(sample_name, travs, trav_to_allele, names, gbwt_phases);
            if (conflict) {
#ifdef debug
#pragma omp critical (cerr)
                cerr << "Conflict for sample " << sample_name << endl;
#endif
                conflicts.insert(sample_name);
            }
            string genotype;
            for (int i = 0; i < chosen_travs.size(); ++i) {
                if (i > 0) {
                    // TODO check flag for phasing
                    genotype += (!gbwt_sample_to_phase_range.empty() || gbwt_trav_finder.get())  ? "|" : "/";
                }
                genotype += (chosen_travs[i] != -1 && (!conflict || keep_conflicted_genotypes))
                    ? std::to_string(trav_to_allele[chosen_travs[i]]) : ".";
                if (this->cluster_threshold < 1.0) {
                    if (*genotype.rbegin() == '.') {
                        v.samples[sample_name]["TS"].push_back(".");
                        v.samples[sample_name]["TL"].push_back(".");
                    } else {
                        // Write the similarity to 3 significant digits.
                        char similarity[32];
                        snprintf(similarity, sizeof(similarity), "%.3g",
                                 trav_to_cluster_info[chosen_travs[i]].first);
                        v.samples[sample_name]["TS"].emplace_back(similarity);
                        v.samples[sample_name]["TL"].push_back(std::to_string(trav_to_cluster_info[chosen_travs[i]].second));
                    }
                }
            }
            v.samples[sample_name]["GT"] = {genotype};
            if (show_path_info && !gbwt_sample_to_phase_range.empty()) {
                for (auto trav : travs) {
                    auto allele = trav_to_allele[trav];
                    if (allele != -1) {
                        v.samples[sample_name]["PI"].push_back(names[trav] + "=" + std::to_string(allele));
                    }
                }
            }
        } else {
            string blank_gt = ".";
            if (gbwt_sample_to_phase_range.count(sample_name)) {
                // note: this is the same logic used when filling in actual genotypes
                int min_phase, max_phase;
                std::tie(min_phase, max_phase) = gbwt_sample_to_phase_range.at(sample_name);
                // shift left by 1 unless min phase is 0
                int sample_ploidy = min_phase == 0 ? max_phase + 1 : max_phase;
                assert(sample_ploidy > 0);
                for (int phase = 1; phase < sample_ploidy; ++phase) {
                    blank_gt += "|.";
                }
            }
            v.samples[sample_name]["GT"] = {blank_gt};
            if (show_path_info && !gbwt_sample_to_phase_range.empty()) {
                v.samples[sample_name]["PI"] = {blank_gt};
            }
        }
    }
    for (auto& conflict_sample : conflicts) {
        v.info["CONFLICT"].push_back(conflict_sample);
    }
}

pair<vector<int>, bool> Deconstructor::choose_traversals(const string& sample_name,
                                                         const vector<int>& travs, const vector<int>& trav_to_allele,
                                                         const vector<string>& trav_to_name,
                                                         const vector<int>& gbwt_phases) const {

    assert(trav_to_name.size() == trav_to_allele.size());
    assert(gbwt_phases.size() == trav_to_name.size());
    assert(!travs.empty());
    // Count how many of this sample's traversals carry each allele.  The table stops at the
    // largest of their alleles, since every later entry would stay 0.
    int max_allele = -1;
    for (int trav : travs) {
        max_allele = std::max(max_allele, trav_to_allele.at(trav));
    }
    vector<int> allele_frequencies(std::max(0, max_allele + 1), 0);
    for (auto trav : travs) {
        // we always want to choose alt over ref when possible in sorting logic below, so
        // cap ref frequency at 1
        int allele = trav_to_allele.at(trav);
        // avoid counting filtered alleles (== -1)
        if (allele >= 0 && (allele > 0 || allele_frequencies[allele] == 0)) {
            ++allele_frequencies[allele];
        }
    }
    // sort on frquency
    function<bool(int, int)> comp = [&] (int trav1, int trav2) {
        auto& trav1_allele = trav_to_allele[trav1];
        auto& trav2_allele = trav_to_allele[trav2];
        // avoid the filtered allele state (== -1)
        auto trav1_af = trav1_allele >= 0 ? allele_frequencies[trav1_allele] : 0;
        auto trav2_af = trav2_allele >= 0 ? allele_frequencies[trav2_allele] : 0;
        if (trav1_af < trav2_af) {
            return true;
        } else if (trav1_af == trav2_af) {
            // prefer non-ref when possible
            if (trav1_allele < trav2_allele) {
                return true;
            } else if (trav1_allele == trav2_allele) {
                return trav_to_name[trav1] < trav_to_name[trav2];
            }
        }
        return false;
    };
    vector<int> sorted_travs = travs;
    std::sort(sorted_travs.begin(), sorted_travs.end(), comp);
    // find the <ploidy> most frequent traversals
    vector<int> most_frequent_travs;

    // try to pull out unique phases if available
    bool has_phasing = gbwt_sample_to_phase_range.count(sample_name) &&
        std::any_of(gbwt_phases.begin(), gbwt_phases.end(), [](int i) { return i >= 0; });
    bool phasing_conflict = false;
    int sample_ploidy = 1;
    int min_phase = 1;
    int max_phase = 1;
    if (has_phasing || !gbwt_sample_to_phase_range.empty()) {
        if (has_phasing) {
            // override ploidy with information about all phases found in input
            std::tie(min_phase, max_phase) = gbwt_sample_to_phase_range.at(sample_name);
            // shift left by 1 unless min phase is 0
            sample_ploidy = min_phase == 0 ? max_phase + 1 : max_phase;
            assert(sample_ploidy > 0);
        } else {
            sample_ploidy = sample_ploidys.at(sample_name);
        }        
        set<int> used_phases;
        for (int i = sorted_travs.size() - 1; i >= 0 && most_frequent_travs.size() < sample_ploidy; --i) {
            int phase = gbwt_phases.at(sorted_travs[i]);
            if (!used_phases.count(phase)) {
                if (trav_to_allele[sorted_travs[i]] >= 0) {
                    most_frequent_travs.push_back(sorted_travs[i]);
                    used_phases.insert(phase);
                }
            } else if (strict_conflict_checking) {
                phasing_conflict = true;
            }
        }
    } else {
        for (int i = sorted_travs.size() - 1; i >= 0 && most_frequent_travs.size() < sample_ploidy; --i) {
            if (trav_to_allele[sorted_travs[i]] >= 0) {
                most_frequent_travs.push_back(sorted_travs[i]);
            }
        }
    }

    // sort by phase
    if (has_phasing) {
        std::sort(most_frequent_travs.begin(), most_frequent_travs.end(),
                  [&](int t1, int t2) {return gbwt_phases.at(t1) < gbwt_phases.at(t2);});
        if (max_phase > 0) {
            // pad out by phase
            assert(most_frequent_travs.empty() || gbwt_phases.at(most_frequent_travs.back()) <= max_phase);
            assert(max_phase < 1000);
            // we normally expect to have phases 1,2,3, ...
            // in this case, we shift them all back, otherwise leave 0-based
            int offset = min_phase != 0 ? -1 : 0;
            vector<int> padded_travs(max_phase + 1 + offset, -1);
            for (auto ft : most_frequent_travs) {
                int phase = gbwt_phases.at(ft) + offset;
                padded_travs.at(phase) = ft;
            }
            swap(padded_travs, most_frequent_travs);
        }
    } else if (!gbwt_sample_to_phase_range.empty()) {
        std::sort(most_frequent_travs.begin(), most_frequent_travs.end(),
                  [&](int t1, int t2) {return gbwt_phases.at(t1) < gbwt_phases.at(t2);});
        vector<int> padded_travs(sample_ploidy, -1);
        for (auto ft : most_frequent_travs) {
            int phase = gbwt_phases.at(ft);
            //std::cerr << "on phase " << phase << std::endl;
            padded_travs.at(phase) = ft;
        }
        swap(padded_travs, most_frequent_travs);
    }
    // check if there's a conflict
    size_t zero_count = std::count(allele_frequencies.begin(), allele_frequencies.end(), 0);
    bool conflict = phasing_conflict || allele_frequencies.size() - zero_count > sample_ploidy;
    return make_pair(most_frequent_travs, conflict);
}

vector<nid_t> Deconstructor::get_context(
    step_handle_t start_step,
    step_handle_t end_step) const {
    if (graph->get_position_of_step(start_step)
        > graph->get_position_of_step(end_step)) {
        std::swap(start_step, end_step);
    }
    // by definition, our start and end are shared among all traversals
    // we establish a graph context sketch including the nodes traversed in the bubble
    // and flanks upstream and downstream of path_jaccard_window bp
    vector<nid_t> context;
    step_handle_t curr = start_step;
    const int check_distance = this->path_jaccard_window; // how far we look in each direction
    int distance_checked = 0;
    while (distance_checked < check_distance && graph->has_previous_step(curr)) {
        curr = graph->get_previous_step(curr);
        auto h = graph->get_handle_of_step(curr);
        context.push_back(graph->get_id(h));
        distance_checked += graph->get_length(h);
    }
    // add the nodes in the bubble
    if (start_step != end_step) {
        curr = start_step;
        context.push_back(graph->get_id(graph->get_handle_of_step(curr)));
        while (graph->has_next_step(curr) &&
               curr != end_step) {
            curr = graph->get_next_step(curr);
            context.push_back(graph->get_id(graph->get_handle_of_step(curr)));
        }
    }
    distance_checked = 0;
    curr = end_step;
    while (distance_checked < check_distance && graph->has_next_step(curr)) {
        curr = graph->get_next_step(curr);
        auto h = graph->get_handle_of_step(curr);
        context.push_back(graph->get_id(h));
        distance_checked += graph->get_length(h);
    }
    std::sort(context.begin(), context.end());
    return context;
}


void Deconstructor::get_traversals(const handle_t& snarl_start, const handle_t& snarl_end,
                                   vector<Traversal>& out_travs,
                                   vector<string>& out_trav_path_names,
                                   vector<pair<step_handle_t, step_handle_t>>& out_trav_steps) const {
    // empty snarl check
    vector<handle_t> next_handles;
    graph->follow_edges(snarl_start, false, [&](handle_t handle) {
            next_handles.push_back(handle);
        });
    if (next_handles.size() == 1 && next_handles.back() == snarl_end) {
#ifdef debug
#pragma omp critical (cerr)
        cerr << "Skipping empty site " << graph_interval_to_string(graph, snarl_start, snarl_end) << endl;
#endif        
        return;
    }
    
#ifdef debug
#pragma omp crtiical (cerr)
    cerr << "Computing traversals of site " << graph_interval_to_string(graph, snarl_start, snarl_end) << endl;
#endif

    // find every traversal that runs through a path in the graph
    std::tie(out_travs, out_trav_steps) = path_trav_finder->find_path_traversals(snarl_start, snarl_end);
    for (const pair<step_handle_t, step_handle_t>& trav_steps : out_trav_steps) {
        out_trav_path_names.push_back(graph->get_path_name(graph->get_path_handle_of_step(trav_steps.first)));
    }
    
    // add in the gbwt traversals
    // after this, all traversals are treated the same, with metadata embedded in their names
    if (gbwt_trav_finder.get() != nullptr) {
        const gbwt::GBWT& gbwt_index = gbwt_trav_finder->get_gbwt();
        pair<vector<Traversal>, vector<gbwt::size_type>> thread_travs = gbwt_trav_finder->find_path_traversals(snarl_start, snarl_end);
        for (int i = 0; i < thread_travs.first.size(); ++i) {
            // We need to get a bunch of metadata about the path, but the GBWT
            // we have might not even have structured path names stored.
            gbwt::size_type path_id = gbwt::Path::id(thread_travs.second[i]);
            if (!gbwt_index.hasMetadata() || !gbwt_index.metadata.hasPathNames() || path_id >= gbwt_index.metadata.paths()) {
                continue;
            }
            
            PathSense sense = gbwtgraph::get_path_sense(gbwt_index, path_id, gbwt_reference_samples);
            
            if (sense == PathSense::HAPLOTYPE) {
                // we count on convention of reference as embedded path above, so only use haplotype paths here.
                // todo: would be nice to be more flexible...
                string path_name = PathMetadata::create_path_name(
                    sense,
                    gbwtgraph::get_path_sample_name(gbwt_index, path_id, sense),
                    gbwtgraph::get_path_locus_name(gbwt_index, path_id, sense),
                    gbwtgraph::get_path_haplotype(gbwt_index, path_id, sense),
                    gbwtgraph::get_path_phase_block(gbwt_index, path_id, sense),
                    gbwtgraph::get_path_subrange(gbwt_index, path_id, sense));
                out_trav_path_names.push_back(path_name);
                out_travs.push_back(std::move(thread_travs.first[i]));
            }
        }
    }
}

unordered_map<string, vector<int>> Deconstructor::add_star_traversals(vector<Traversal>& travs,
                                                                      vector<string>& names,
                                                                      vector<vector<int>>& trav_clusters,
                                                                      vector<pair<double, int64_t>>& trav_cluster_info,
                                                                      const unordered_map<string, vector<int>>& parent_haplotypes) const {
    // Delegate to the shared implementation in traversal_clusters.cpp
    return vg::add_star_traversals(travs, names, trav_clusters, trav_cluster_info,
                                   parent_haplotypes, this->sample_names);
}


bool Deconstructor::deconstruct_site(const handle_t& snarl_start, const handle_t& snarl_end,
                                     const ChildContext* in_context,
                                     vector<ChildContext>* out_child_contexts) {


    vector<Traversal> travs;
    vector<string> trav_path_names;
    // note that this vector (unlike the above two) is for embedded paths only (not GBWT)
    vector<pair<step_handle_t, step_handle_t>> trav_steps;

    // compute all the traversals from embedded paths and gbwt
    this->get_traversals(snarl_start, snarl_end, travs, trav_path_names, trav_steps);
    int64_t trav_count = travs.size();
    int64_t trav_step_count = trav_steps.size();

    if (travs.empty()) {
#ifdef debug
        cerr << "Skipping site because no traversals were found " << graph_interval_to_string(graph, snarl_start, snarl_end) << endl;
#endif
        return false;        
    }
    
    // pick out the traversal corresponding to an embedded reference path, breaking ties consistently
    string ref_trav_name;
    for (int i = 0; i < travs.size(); ++i) {
        const string& path_trav_name = trav_path_names[i];
#ifdef debug
#pragma omp critical (cerr)
        {
            cerr << "Traversal " << i << ": name=" << path_trav_name << ", size=" << travs[i].size();
            if (i < trav_steps.size()) {
                cerr << ", start=" << graph->get_position_of_step(trav_steps[i].first)
                     << ", end=" << graph->get_position_of_step(trav_steps[i].second) << endl;
            }
            cerr << " trav=" << traversal_to_string(graph, travs[i], 100000) << endl;
        }
#endif
        bool ref_path_check = ref_paths.count(path_trav_name);
        // Prefer a base reference over its gref copy when both are selected: they carry
        // the same sequence, but a gref name sorts before the path it was copied from
        // (gref_x < x), so name order alone would put the derived name on the record.
        bool better_ref = ref_trav_name.empty();
        if (!better_ref) {
            bool best_is_gref = GrefCover::is_gref_derived(ref_trav_name);
            bool this_is_gref = GrefCover::is_gref_derived(path_trav_name);
            better_ref = best_is_gref != this_is_gref ? best_is_gref
                                                      : path_trav_name < ref_trav_name;
        }
        if (ref_path_check && better_ref) {
            ref_trav_name = path_trav_name;
#ifdef debug
#pragma omp critical (cerr)
            cerr << "Setting ref_trav_name " << ref_trav_name << endl;
#endif
        }
    }
    
    // remember all the reference traversals (there can be more than one only in the case of a
    // cycle in the reference path

    // in case of cycles, we need our allele traversals to be associated to the correct reference position
    // this is done with the path jaccard metric over all overlapping reference paths the given path_jaccard_window size
    vector<int> ref_travs;
    // hacky subpath support -- gets added to variant on output
    vector<int64_t> ref_offsets;
    if (!ref_trav_name.empty()) {
        for (int i = 0; i < trav_steps.size(); ++i) {
            const string& path_trav_name = trav_path_names.at(i);
            if (path_trav_name == ref_trav_name) {
                subrange_t subrange;
                Paths::strip_subrange(path_trav_name, &subrange);
                int64_t sub_offset = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
                ref_travs.push_back(i);
                ref_offsets.push_back(sub_offset);
#ifdef debug
#pragma omp critical (cerr)
                cerr << "Adding ref_trav idx=" << i << " offset=" << sub_offset << " because " << path_trav_name << " == " << ref_trav_name << endl;
#endif                
            }
        }
    }

    // there's no reference path through the snarl, so we can't make a variant
    // (todo: should we try to detect this before computing traversals?)
    if (ref_travs.empty()) {
#ifdef debug
#pragma omp critical (cerr)
        cerr << "Skipping site because no reference traversal was found " << graph_interval_to_string(graph, snarl_start, snarl_end) << endl;
#endif
        return false;
    }

    // there's not alt path through the snarl, so we can't make an interesting variant
    if (travs.size() < 2) {
#ifdef debug
#pragma omp critical (cerr)
        cerr << "Skipping site because no alt traversal was found " << graph_interval_to_string(graph, snarl_start, snarl_end) << endl;
#endif
        return false;
    }

    // XXX CHECKME this assumes there is only one reference path here, and that multiple traversals are due to cycles
    
    // we collect windows around the reference traversals
    // to compare with equivalent windows from the alternate allele paths
    // we will associate these 1:1 with reference traversals

    // remember that path_travs := pair<vector<Traversal>, vector<pair<step_handle_t, step_handle_t> > > path_travs;

    // map from each path_trav index to the ref_trav index it best maps to
    vector<int> path_trav_to_ref_trav;

    if (ref_travs.size() > 1 && this->path_jaccard_window) {
        path_trav_to_ref_trav.resize(trav_steps.size());
#ifdef debug
#pragma omp critical (cerr)
        cerr << "Multiple ref traversals!" << endl;
#endif
        vector<vector<nid_t>> ref_contexts(ref_travs.size());
#pragma omp parallel for schedule(dynamic,1)
        for (size_t i = 0; i < ref_travs.size(); ++i) {
            ref_contexts[i] = get_context(trav_steps[ref_travs[i]].first, trav_steps[ref_travs[i]].second);
        }

        // now for each traversal, we compute and equivalent context and match it to a ref context
        // using a jaccard metric over node ids
#pragma omp parallel for schedule(dynamic,1)
        for (size_t i = 0; i < trav_steps.size(); ++i) {
            vector<nid_t> context = get_context(trav_steps[i].first, trav_steps[i].second);
            // map jaccard metric to the index of the ref_trav
            vector<pair<double, int>> ref_mappings;
            for (uint64_t j = 0; j < ref_travs.size(); ++j) {
                ref_mappings.push_back(make_pair(
                                           jaccard_coefficient(
                                               ref_contexts[j],
                                               context),
                                           ref_travs[j]));
            }
            std::stable_sort(ref_mappings.begin(), ref_mappings.end());
            // the best is the last, which has the highest jaccard
            path_trav_to_ref_trav[i] = ref_mappings.back().second;
        }
    }

    // the sample name of each traversal, for get_traversal_order()
    vector<string> trav_sample_names(trav_count);
    for (int64_t i = 0; i < trav_count; ++i) {
        if (!trav_path_names[i].empty()) {
            trav_sample_names[i] = get_path_sample_name(trav_path_names[i]);
        }
    }

    // we write a variant for every reference traversal
    // (optionally) selecting the subset of path traversals that are 1:1
    for (size_t i = 0; i < ref_travs.size(); ++i) {
        // we zap these to their original size, as the nesting logic can add
        // dummy traversals and these are reference-specific (and so need to be cleaned each iteration here)
        travs.resize(trav_count);
        trav_path_names.resize(trav_count);
        trav_steps.resize(trav_step_count);
        auto& ref_trav_idx = ref_travs[i];
        auto& ref_trav_offset = ref_offsets[i];

        const Traversal& ref_trav = travs[ref_trav_idx];

        vcflib::Variant v;
        v.quality = 60;

        // in VCF we usually just want the contig
        string contig_name = PathMetadata::parse_locus_name(ref_trav_name);
        if (contig_name == PathMetadata::NO_LOCUS_NAME) {
            contig_name = ref_trav_name;
        } else if (long_ref_contig) {
            // the sample name isn't unique enough, so put a full ugly name in the vcf
            if (PathMetadata::parse_sense(ref_trav_name) == PathSense::GENERIC) {
                contig_name = ref_trav_name;
            } else {
                contig_name = PathMetadata::create_path_name(PathSense::REFERENCE,
                                                             PathMetadata::parse_sample_name(ref_trav_name),
                                                             contig_name,
                                                             PathMetadata::parse_haplotype(ref_trav_name),
                                                             PathMetadata::NO_PHASE_BLOCK,
                                                             PathMetadata::NO_SUBRANGE);
            }
        }
            
        // write variant's sequenceName (VCF contig)
        v.sequenceName = contig_name;

        // Map our snarl endpoints to oriented positions in the embedded path in the graph
        handle_t first_path_handle;
        size_t first_path_pos;
        bool use_start;
        step_handle_t start_step = trav_steps[ref_trav_idx].first;
        step_handle_t end_step = trav_steps[ref_trav_idx].second;
        handle_t start_handle = graph->get_handle_of_step(start_step);
        handle_t end_handle = graph->get_handle_of_step(end_step);
        size_t start_pos = graph->get_position_of_step(start_step);
        size_t end_pos = graph->get_position_of_step(end_step);
        use_start = start_pos < end_pos;
        first_path_handle = use_start ? start_handle : end_handle;
        first_path_pos = use_start ? start_pos : end_pos;
            
        // Get the first visit of our snarl traversal
        const handle_t& first_trav_handle = use_start ? ref_trav.front() : ref_trav.back();

        char prev_char;
        if ((use_start && graph->get_is_reverse(first_trav_handle) == graph->get_is_reverse(first_path_handle)) ||
            (!use_start && graph->get_is_reverse(first_trav_handle) != graph->get_is_reverse(first_path_handle))) {
            // Our path and traversal have consistent orientation.  leave off the end of the start node going forward
            first_path_pos += graph->get_length(first_path_handle);
            prev_char = ::toupper(graph->get_sequence(first_path_handle)[graph->get_length(first_path_handle) - 1]);
        } else {
            // They are flipped: leave off the beginning of the start node going backward
            prev_char = reverse_complement(::toupper(graph->get_sequence(first_path_handle)[0]));
        }
            
        // shift from 0-based to 1-based for VCF
        first_path_pos += 1;

        v.position = first_path_pos + ref_trav_offset;

        // Spell the ID in the orientation the reference traverses the snarl.  The snarl finder
        // stores a snarl in whichever orientation it happened to root it, so without this the
        // ID can contradict the orientation of the record's own POS/REF/ALT, and -- worse --
        // differs from the ID vg call emits for the same site, which flips the snarl to the
        // reference before genotyping (graph_caller.cpp, "orient the snarl along the reference
        // path").  Measured before this change: deconstruct spelled 26% of chrOther-v2.1 sites
        // and 8.8% of chr22 sites the other way round from call, so IDs and PS chains from the
        // two tools could not be compared, and anything keying on the ID had to try both.
        //
        // use_start is exactly the test: it is start_pos < end_pos on the reference path.
        //
        // PS follows automatically.  chrom_of_name is keyed on the emitted ID, and the
        // ancestor walk in update_nesting_info_tags() already looks up both spellings, so the
        // parent it records is whichever one the VCF actually contains.
        v.id = use_start ? site_name(*graph, snarl_start, snarl_end, vcf_writer.translation())
                         : site_name(*graph, graph->flip(snarl_end), graph->flip(snarl_start),
                                     vcf_writer.translation());
            
        // Convert the snarl traversals to strings and add them to the variant
        vector<bool> use_trav(travs.size());
        if (path_trav_to_ref_trav.size()) {
            for (uint64_t i = 0; i < use_trav.size(); ++i) {
                use_trav[i] = (ref_trav_idx == path_trav_to_ref_trav[i]);
            }
        } else {
            for (uint64_t i = 0; i < use_trav.size(); ++i) {
                use_trav[i] = true;
            }
        }

        if (std::none_of(use_trav.begin(), use_trav.end(), [](bool b) {return b;})) {
            // no alts were jaccard-assigned to this reference, so abort before an assertion gets tripped
            continue;
        }

        // Sort the traversals for clustering
        vector<int> sorted_travs = get_traversal_order(graph, travs, trav_path_names, ref_travs, ref_trav_idx, use_trav,
                                                       trav_sample_names);

        // similarity clustering (over interior handles) on traversals
        vector<pair<double, int64_t>> trav_cluster_info;
        vector<int> unused_child_snarl_mapping;
        vector<vector<int>> trav_clusters;

        // If cluster_threshold is below 1 and cluster_min_allele_len is above 0, skip clustering at
        // sites whose core length is below cluster_min_allele_len.  The core length is the length
        // of the longest allele once the prefix and suffix common to every allele are stripped.
        // This lets the clustering apply to structural variants only.
        bool do_clustering = true;
        if (cluster_min_allele_len > 0 && cluster_threshold < 1.0) {
            // The traversals that become alleles: everything get_traversal_order kept, plus the
            // reference, which get_alleles() spells as allele 0 whether or not use_trav has it.
            // Not every use_trav member -- get_traversal_order drops used traversals that are OTHER
            // reference traversals, and those never become alleles.  No star can be here:
            // add_star_traversals runs further down.
            auto for_each_measured = [&](const function<bool(const Traversal&)>& fn) {
                if (!fn(travs[ref_trav_idx])) {
                    return;
                }
                for (int idx : sorted_travs) {
                    if (idx != ref_trav_idx && !fn(travs[idx])) {
                        return;
                    }
                }
            };
            // Conservative pre-filter: core length can never exceed the longest interior, so if no
            // measured traversal reaches the threshold we are done without building a single
            // string.  Sites that fail it therefore cost no more than before.  Sites that pass do
            // cost more -- one interior string per traversal here, against one per cluster in
            // get_alleles -- so 2x when nothing collapses, and more when many haplotypes share a
            // cluster.
            bool interior_reaches = false;
            for_each_measured([&](const Traversal& t) {
                int64_t len = 0;
                for (size_t k = 1; k + 1 < t.size() && !interior_reaches; ++k) {
                    len += graph->get_length(t[k]);
                    interior_reaches = len >= cluster_min_allele_len;
                }
                return !interior_reaches;
            });
            do_clustering = false;
            if (interior_reaches) {
                // The allele strings do not exist yet -- get_alleles() runs after clustering -- so
                // rebuild the set this record would emit without clustering, because
                // cluster_min_allele_len applies to the core length of that set.  This is exact
                // rather than approximate: the only transforms get_alleles applies afterwards are
                // reverse-complementing every allele and prepending a common anchor base, and core
                // length is invariant to both.
                vector<string> unclustered_alleles;
                unclustered_alleles.reserve(sorted_travs.size() + 1);
                for_each_measured([&](const Traversal& t) {
                    string allele;
                    for (size_t k = 1; k + 1 < t.size(); ++k) {
                        allele += toUppercase(graph->get_sequence(t[k]));
                    }
                    unclustered_alleles.push_back(std::move(allele));
                    return true;
                });
                do_clustering = allele_core_length(unclustered_alleles) >= cluster_min_allele_len;
            }
        }

        if (do_clustering) {
            trav_clusters = cluster_traversals(graph, travs, sorted_travs,
                                               vector<pair<handle_t, handle_t>>(),
                                               cluster_threshold,
                                               trav_cluster_info,
                                               unused_child_snarl_mapping,
                                               &travs[ref_trav_idx]);
        } else {
            // Trivial clusters (one per used traversal) in sorted_travs order.
            // Mirrors what cluster_traversals would return when nothing collapses.
            trav_cluster_info.assign(travs.size(), make_pair(-1.0, (int64_t)0));
            for (int idx : sorted_travs) {
                trav_clusters.push_back({idx});
                trav_cluster_info[idx] = make_pair(1.0, (int64_t)0);
            }
        }

#ifdef debug
        cerr << "cluster priority";
        for (const auto& t: sorted_travs) {
            cerr << " " << t;
        }
        cerr << endl;
        for (const auto& tc : trav_clusters) {
            cerr << "traversal cluster: { ";
            for (const auto& t: tc) {
                cerr << t << "(" << trav_cluster_info[t].first << "," << trav_cluster_info[t].second << ") ";
            }
            cerr << " }" << endl;
        }
#endif

        // Track sample haplotypes for passing to children (used by star alleles)
        unordered_map<string, vector<int>> sample_to_haps;

        // Only run nested-specific logic when we have context from parent
        // (i.e., when using top-down processing, not flat processing)
        if (in_context != nullptr) {
            // if the reference traversal is also an alt traversal, we pop out an extra copy
            // todo: this is a hack add add off-reference support while keeping the current
            // logic where the reference traversal is always distinct from the alts. this step
            // could be avoided, but it would come at the cost of some detailed refactoring of the
            // allele getting code...
            string ref_sample_name = PathMetadata::parse_sample_name(trav_path_names[ref_trav_idx]);
            if (this->sample_names.count(ref_sample_name)) {
                int alt_trav_copy = travs.size();
                travs.push_back(travs[ref_trav_idx]);
                trav_path_names.push_back(trav_path_names[ref_trav_idx]);
                trav_cluster_info.push_back(make_pair(0, 0));
                if (trav_steps.size() == travs.size()) {
                    trav_steps.push_back(trav_steps[ref_trav_idx]);
                }
                bool found_cluster = false;
                for (vector<int>& cluster : trav_clusters) {
                    if (cluster[0] == ref_trav_idx) {
                        found_cluster =true;
                        cluster.push_back(alt_trav_copy);
                        break;
                    }
                }
                assert(found_cluster == true);
            }

            // add in the star alleles -- these are alleles that were genotyped in the parent but not
            // the current allele, and are treated as *'s in VCF.
            if (this->star_allele && in_context != nullptr && !in_context->empty()) {
                sample_to_haps = add_star_traversals(travs, trav_path_names, trav_clusters, trav_cluster_info,
                                                     *in_context->sample_to_haplotypes);
            }
        }

        vector<int> trav_to_allele = get_alleles(v, travs, trav_steps,
                                                 ref_trav_idx,
                                                 trav_clusters,
                                                 prev_char, use_start);


#ifdef debug
        assert(trav_to_allele.size() == travs.size());
        cerr << "trav_to_allele =";
        for (const auto& tta : trav_to_allele) {
            cerr << " " << tta;
        }
        cerr << endl;
#endif

        // Fill in the genotypes
        get_genotypes(v, trav_path_names, trav_to_allele, trav_cluster_info);

        // Note: LV and PS tags are computed by update_nesting_info_tags() in write_variants()
        // when include_nested is true (same as vg call)

        // Only populate child contexts when:
        // 1. Star alleles are enabled (context only needed for star allele detection)
        // 2. We have a place to put them (out_child_contexts != nullptr)
        // 3. This is the first reference traversal (i == 0 to avoid duplicate work)
        // 4. There's exactly one reference traversal (no cycles) - for cyclic references,
        //    we don't pass context to children and let them process independently
        if (this->star_allele && i == 0 && out_child_contexts != nullptr && ref_travs.size() == 1) {
            // Build sample_to_haps from ALL current traversals (for star alleles)
            // This includes ALL haplotypes at the parent level, which is needed for
            // add_star_traversals to detect missing haplotypes at nested sites
            if (sample_to_haps.empty()) {
                for (int64_t ti = 0; ti < trav_path_names.size(); ++ti) {
                    PathNameInfo name_info = get_path_name_info(trav_path_names[ti]);
                    string sample_name = std::move(name_info.sample_name);
                    if (sample_name.empty()) {
                        sample_name = trav_path_names[ti];
                    }
                    auto phase = name_info.haplotype;
                    if (!sample_name.empty() && phase == PathMetadata::NO_HAPLOTYPE) {
                        phase = 0;
                    }
                    sample_to_haps[sample_name].push_back(phase);
                }
            }

            // Create a shared_ptr to the map so all children share the same data
            // (avoids copying the map for each child, major memory optimization)
            auto shared_haps = std::make_shared<const unordered_map<string, vector<int>>>(std::move(sample_to_haps));

            // Pass the shared map to ALL children
            for (int64_t j = 0; j < out_child_contexts->size(); ++j) {
                out_child_contexts->at(j).sample_to_haplotypes = shared_haps;
            }
        }

        // we only bother printing out sites with at least 1 non-reference allele
        if (!std::all_of(trav_to_allele.begin(), trav_to_allele.end(), [](int i) { return (i == 0 || i == -1); })) {
            // run vcffixup to add some basic INFO like AC
            vcf_writer.vcf_fixup(v);
            bool added = vcf_writer.add_variant(v);
            if (!added) {
                stringstream ss;
                ss << v;
                cerr << "Warning [vg deconstruct]: Skipping variant at " << v.sequenceName << ":" << v.position
                     << " with ID=" << v.id << " because its line length of " << ss.str().length() << " exceeds vg's limit of "
                     << SortedVCFWriter::max_vcf_line_length << endl;
                return false;
            }
        } else {
            // No variant here, but a nested record may still need this site's reference interval
            // for its RC/RS/RD: we are the only thing standing between it and the reference, and
            // once we return there is nothing left that knows where this snarl sits. So the
            // record goes to the writer hidden, which keeps just the interval.
            vcf_writer.add_variant(v, 0, true);
        }
    }
    return true;
}

Deconstructor::PathNameInfo Deconstructor::get_path_name_info(const string& path_name) const {
    auto found = path_name_info.find(path_name);
    if (found != path_name_info.end()) {
        return found->second;
    }
    PathNameInfo info;
    info.sample_name = PathMetadata::parse_sample_name(path_name);
    info.haplotype = PathMetadata::parse_haplotype(path_name);
    info.other_reference_view = is_other_reference_view(path_name);
    return info;
}

string Deconstructor::get_path_sample_name(const string& path_name) const {
    auto found = path_name_info.find(path_name);
    if (found != path_name_info.end()) {
        return found->second.sample_name;
    }
    return PathMetadata::parse_sample_name(path_name);
}

bool Deconstructor::is_other_reference_view(const string& path_name) const {
    // A gref cover writes the reference twice: once under its own name and once in the
    // gref_ namespace, plus the gref fragments.  Whichever of the two we were asked to
    // deconstruct against, the other one is not a sample -- it's the same sequence.
    // The naming convention makes both directions a lookup:
    if (GrefCover::is_gref_derived(path_name)) {
        // A gref path, and we're deconstructing against the base reference.
        return true;
    }
    // A base path whose gref copy is one of our references, so we're deconstructing
    // against the gref reference.  Other assemblies don't have a gref copy and so stay
    // samples.
    return this->ref_paths.count(GrefCover::make_gref_copy_name(path_name)) > 0;
}

void Deconstructor::find_samples() {
    // Keep track of the non-reference paths in the graph.  They'll be our sample names
    ref_samples.clear();
    set<size_t> ref_haplotypes;
    for (const string& ref_path_name : ref_paths) {
        ref_samples.insert(PathMetadata::parse_sample_name(ref_path_name));
        ref_haplotypes.insert(PathMetadata::parse_haplotype(ref_path_name));
    }
    if (!long_ref_contig) {
        long_ref_contig = ref_samples.size() > 1 || ref_haplotypes.size() > 1;
    }
    // Samples that only exist in this graph as the other view of a reference we were
    // asked to deconstruct against.  is_other_reference_view() catches those paths one by
    // one, but a sample also survives through its *other* contigs when only one contig's
    // reference is selected, and then it contributes an all-reference column.
    // Ask the question in the direction that survives round-tripping.  Going the other
    // way -- from a selected gref reference back to its base path by dropping the prefix
    // -- does not work: make_gref_copy_name() drops the phase block (a reference-sense
    // name cannot carry one), so gref_GRCh38#0#chr1 does not name GRCh38#0#chr1#0, which
    // is what a GFA without an RS header gives you.
    other_ref_samples.clear();
    // Parse the names of the graph's paths and the GBWT's paths here, once, for use at every site.
    // These are the names that get_traversals() gives the traversals.  Then note the sample if the
    // path is the other view of a reference.
    path_name_info.clear();
    auto note_path_name = [&](const string& path_name, const string& sample_name) {
        auto found = path_name_info.find(path_name);
        if (found == path_name_info.end()) {
            PathNameInfo info;
            info.sample_name = PathMetadata::parse_sample_name(path_name);
            info.haplotype = PathMetadata::parse_haplotype(path_name);
            info.other_reference_view = is_other_reference_view(path_name);
            found = path_name_info.emplace(path_name, std::move(info)).first;
        }
        if (!ref_paths.count(path_name) && sample_name != PathMetadata::NO_SAMPLE_NAME &&
            found->second.other_reference_view) {
            other_ref_samples.insert(sample_name);
        }
    };
    graph->for_each_path_handle([&](const path_handle_t& path_handle) {
        note_path_name(graph->get_path_name(path_handle),
                                  graph->get_sample_name(path_handle));
    });
    if (gbwt) {
        // The haplotypes are only visible through the GBWT here -- the overlay does not
        // enumerate them -- and the base reference is one of them whenever it is
        // haplotype sense, so this scan is the only thing that can spot it.
        for (size_t i = 0; i < gbwt->metadata.paths(); i++) {
            PathSense sense = gbwtgraph::get_path_sense(*gbwt, i, gbwt_reference_samples);
            note_path_name(PathMetadata::create_path_name(
                                          sense,
                                          gbwtgraph::get_path_sample_name(*gbwt, i, sense),
                                          gbwtgraph::get_path_locus_name(*gbwt, i, sense),
                                          gbwtgraph::get_path_haplotype(*gbwt, i, sense),
                                          gbwtgraph::get_path_phase_block(*gbwt, i, sense),
                                          gbwtgraph::get_path_subrange(*gbwt, i, sense)),
                                      gbwtgraph::get_path_sample_name(*gbwt, i, sense));
        }
    }

    sample_names.clear();
    unordered_map<string, set<int>> sample_to_haps;

    // We always want generic and reference paths, since we do our own designated deconstruction reference dropping.
    std::unordered_set<PathSense> wanted_senses{PathSense::GENERIC, PathSense::REFERENCE};

    // If we're using a GBWT, we don't want to include any haplotypes in the
    // input graph, because we want the haplotypes from the GBWT instead (even
    // if the haplotypes in ther input graph are actually backed by the
    // provided GBWT). If we aren't, we want the haplotypes from the input
    // graph included.
    if (!gbwt) {
        wanted_senses.insert(PathSense::HAPLOTYPE);
    }

    // TODO: Should we unify around using haplotype-sense paths and not the
    // GBWT API?

    // find sample names from paths
    graph->for_each_path_of_sense(wanted_senses, [&](const path_handle_t& path_handle) {
        string path_name = graph->get_path_name(path_handle);
        if (!this->ref_paths.count(path_name)) {
            // This isn't a designated decosntruction reference path.
            // Note that we allow alt paths through here.

            if (is_other_reference_view(path_name)) {
                // It's the same reference we're deconstructing against, seen through the
                // other of the base/gref pair.  It would genotype as all-reference and
                // inflate AC/AF/AN/NS, so it isn't a sample.
                return;
            }

            string sample_name = graph->get_sample_name(path_handle);
            if (other_ref_samples.count(sample_name)) {
                // Another contig of a sample that is the other view of our reference.
                return;
            }
            // for backward compatibility
            if (sample_name == PathMetadata::NO_SAMPLE_NAME) {
                sample_name = path_name;
            }
            if (!ref_samples.count(sample_name)) {
                size_t haplotype = graph->get_haplotype(path_handle);
                if (haplotype == PathMetadata::NO_HAPLOTYPE) {
                    haplotype = 0;
                }
                if (haplotype > 10) {
                    cerr << "Warning [vg deconstruct]: Suspiciously large haplotype, " << haplotype
                         << ", parsed from path, " << path_name << ": This will leed to giant GT entries.";
                }
                sample_to_haps[sample_name].insert((int)haplotype);
                sample_names.insert(sample_name);
            }
        }
    });
    
    // add in the GBWT sample names
    if (gbwt) {
        // add in sample names from the gbwt
        for (size_t i = 0; i < gbwt->metadata.paths(); i++) {
            PathSense sense = gbwtgraph::get_path_sense(*gbwt, i, gbwt_reference_samples);
            if (sense == PathSense::HAPLOTYPE) {
                string path_name = PathMetadata::create_path_name(
                    sense,
                    gbwtgraph::get_path_sample_name(*gbwt, i, sense),
                    gbwtgraph::get_path_locus_name(*gbwt, i, sense),
                    gbwtgraph::get_path_haplotype(*gbwt, i, sense),
                    gbwtgraph::get_path_phase_block(*gbwt, i, sense),
                    gbwtgraph::get_path_subrange(*gbwt, i, sense));
                if (!this->ref_paths.count(path_name) && !is_other_reference_view(path_name)) {
                    string sample_name = gbwtgraph::get_path_sample_name(*gbwt, i, sense);
                    if (!ref_samples.count(sample_name) && !other_ref_samples.count(sample_name)) {
                        auto phase = gbwtgraph::get_path_haplotype(*gbwt, i, sense);
                        if (phase == PathMetadata::NO_HAPLOTYPE) {
                            // Default to 0.
                            phase = 0;
                        }
                        if (phase > 10) {
                            cerr << "Warning [vg deconstruct]: Suspiciously large haplotype, " << phase
                                 << ", parsed from GBWT thread, " << path_name << ": This will leed to giant GT entries.";
                        }
                        sample_to_haps[sample_name].insert((int)phase);
                        sample_names.insert(sample_name);
                    }
                }
            }
        }
    }

    if (sample_to_haps.empty()) {
        cerr << "Error [vg deconstruct]: No paths other than selected reference(s) found in the graph, "
             << "so no alt alleles can be generated. Note that exhaustive path-free traversal finding "
             << "is no longer supported, and vg deconstruct now only works on embedded paths and GBWT "
             << "threads." << endl;
        exit(1);
    }

    // find some stats about the haplotypes for each sample    
    gbwt_sample_to_phase_range.clear();
    sample_ploidys.clear();
    for (auto& sample_haps : sample_to_haps) {
        sample_ploidys[sample_haps.first] = sample_haps.second.size();
        gbwt_sample_to_phase_range[sample_haps.first] = make_pair(*sample_haps.second.begin(), *sample_haps.second.rbegin());
    }
}

void Deconstructor::declare_fields() {
    // The records have AT unless they have UT, its untangled form, which is declared last.
    if (!untangle_allele_traversals) {
        vcf_writer.add_info_line(
            "##INFO=<ID=AT,Number=R,Type=String,Description=\"Allele Traversal as path in "
            "graph\">");
    }
    if (show_path_info && !gbwt_sample_to_phase_range.empty()) {
        vcf_writer.add_format_line(
            "##FORMAT=<ID=PI,Number=.,Type=String,Description=\"Path information. Original vg path "
            "name for sample as well as its allele (can be many paths per sample)\">");
    }
    if (!gbwt_sample_to_phase_range.empty() || gbwt) {
        string conflict_line = "##INFO=<ID=CONFLICT,Number=.,Type=String,Description=\"Sample "
                               "names for which there are multiple paths in the graph with "
                               "conflicting alleles";
        if (!gbwt && show_path_info) {
            conflict_line += " (details in PI field)";
        }
        vcf_writer.add_info_line(conflict_line + "\">");
    }
    if (!gbwt_sample_to_phase_range.empty() && cluster_threshold < 1) {
        vcf_writer.add_format_line(
            "##FORMAT=<ID=TS,Number=1,Type=Float,Description=\"Similarity between the sample's "
            "actual path and its allele\">");
        vcf_writer.add_format_line(
            "##FORMAT=<ID=TL,Number=1,Type=Integer,Description=\"Length difference between the "
            "sample's actual path and its allele\">");
    }
    vcf_writer.add_info_line(
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Total number of alternate alleles in "
        "called genotypes\">");
    vcf_writer.add_info_line(
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Estimated allele frequency in the range "
        "(0,1]\">");
    vcf_writer.add_info_line(
        "##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">");
    vcf_writer.add_info_line(
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called "
        "genotypes\">");
    if (untangle_allele_traversals) {
        vcf_writer.add_info_line(
            "##INFO=<ID=UT,Number=R,Type=String,Description=\"Untangled allele Traversal with "
            "reference node start and end positions, format: [>|<][id]_[start|.]_[end|.], with '.' "
            "indicating non-reference nodes.\">");
    }
}

vector<SortedVCFWriter::ReferenceContig> Deconstructor::reference_contigs() const {
    // The longest any reference path of each contig reaches, by contig name.
    map<string, size_t> contig_lengths;
    for (const string& refpath : ref_paths) {
        assert(graph->has_path(refpath));
        size_t path_len = 0;
        path_handle_t path_handle = graph->get_path_handle(refpath);
        for (handle_t handle : graph->scan_path(path_handle)) {
            path_len += graph->get_length(handle);
        }
        string locus_name = graph->get_locus_name(path_handle);
        if (locus_name == PathMetadata::NO_LOCUS_NAME) {
            locus_name = refpath;
        } else if (long_ref_contig) {
            // the sample name isn't unique enough, so put a full ugly name in the vcf
            if (graph->get_sense(path_handle) == PathSense::GENERIC) {
                locus_name = graph->get_path_name(path_handle);
            } else {
                locus_name = PathMetadata::create_path_name(PathSense::REFERENCE,
                                                            graph->get_sample_name(path_handle),
                                                            locus_name,
                                                            graph->get_haplotype(path_handle),
                                                            PathMetadata::NO_PHASE_BLOCK,
                                                            PathMetadata::NO_SUBRANGE);
            }
        }

        subrange_t subrange = graph->get_subrange(path_handle);
        size_t offset = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
        contig_lengths[locus_name] = std::max(contig_lengths[locus_name], path_len + offset);
    }
    vector<SortedVCFWriter::ReferenceContig> contigs;
    for (const auto& [name, length] : contig_lengths) {
        contigs.push_back({name, length});
    }
    return contigs;
}

void Deconstructor::deconstruct_graph(SnarlManager* snarl_manager) {
    // Simple flat processing of all snarls without context passing.
    // More memory-efficient than top-down approach when star alleles aren't needed.

    vector<const Snarl*> snarls;
    vector<const Snarl*> queue;

    // Read all snarls into a list
    snarl_manager->for_each_top_level_snarl([&](const Snarl* snarl) {
        queue.push_back(snarl);
    });
    if (include_nested) {
        while (!queue.empty()) {
            const Snarl* snarl = queue.back();
            queue.pop_back();
            snarls.push_back(snarl);
            const vector<const Snarl*>& children = snarl_manager->children_of(snarl);
            queue.insert(queue.end(), children.begin(), children.end());
        }
    } else {
        swap(snarls, queue);
    }

    // Process all snarls in parallel (no context passing)
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < snarls.size(); i++) {
        deconstruct_site(graph->get_handle(snarls[i]->start().node_id(), snarls[i]->start().backward()),
                         graph->get_handle(snarls[i]->end().node_id(), snarls[i]->end().backward()));
    }
}

void Deconstructor::deconstruct_graph_top_down(SnarlManager* snarl_manager) {
    // logic copied from vg call (graph_caller.cpp)

    size_t thread_count = get_thread_count();
    // Used to recurse on children of parents that can't be called
    vector<vector<pair<const Snarl*, ChildContext>>> snarl_queue(thread_count);

    // Run the deconstructor on a snarl, and queue up the children
    auto process_snarl = [&](const Snarl* snarl, ChildContext context) {
        if (!snarl_manager->is_trivial(snarl, *graph)) {
            const vector<const Snarl*>& children = snarl_manager->children_of(snarl);
            vector<ChildContext> out_child_contexts(children.size());
            deconstruct_site(graph->get_handle(snarl->start().node_id(), snarl->start().backward()),
                             graph->get_handle(snarl->end().node_id(), snarl->end().backward()),
                             include_nested ? &context : nullptr,
                             include_nested ? &out_child_contexts : nullptr);
            if (include_nested) {
                vector<pair<const Snarl*, ChildContext>>& thread_queue = snarl_queue[omp_get_thread_num()];
                for (int64_t i = 0; i < children.size(); ++i) {
                    thread_queue.push_back(make_pair(children[i], out_child_contexts[i]));
                }
            }
        }
    };

    // Start with the top level snarls (no parent context)
    vector<pair<const Snarl*, ChildContext>> top_level_snarls;
    snarl_manager->for_each_top_level_snarl([&](const Snarl* snarl) {
        ChildContext empty_context;
        top_level_snarls.push_back(make_pair(snarl, empty_context));
    });
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < top_level_snarls.size(); ++i) {
        process_snarl(top_level_snarls[i].first, top_level_snarls[i].second);
    }

    // Then recurse on any children the snarl caller failed to handle
    while (!std::all_of(snarl_queue.begin(), snarl_queue.end(),
                        [](const vector<pair<const Snarl*, ChildContext>>& snarl_vec) {return snarl_vec.empty();})) {
        vector<pair<const Snarl*, ChildContext>> cur_queue;
        for (vector<pair<const Snarl*, ChildContext>>& thread_queue : snarl_queue) {
            cur_queue.reserve(cur_queue.size() + thread_queue.size());
            std::move(thread_queue.begin(), thread_queue.end(), std::back_inserter(cur_queue));
            thread_queue.clear();
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < cur_queue.size(); ++i) {
            process_snarl(cur_queue[i].first, cur_queue[i].second);
        }
    }
}

/**
 * Convenience wrapper function for deconstruction of multiple paths.
 */
void Deconstructor::deconstruct(vector<string> ref_paths, const PathPositionHandleGraph* graph, SnarlManager* snarl_manager,
                                const SnarlDecomposition* nesting_sites,
                                bool include_nested,
                                int context_jaccard_window,
                                bool untangle_traversals,
                                bool keep_conflicted,
                                bool strict_conflicts,
                                bool long_ref_contig,
                                double cluster_threshold,
                                int64_t cluster_min_allele_len,
                                gbwt::GBWT* gbwt,
                                bool star_allele) {

    this->graph = graph;
    this->ref_paths = set<string>(ref_paths.begin(), ref_paths.end());
    this->include_nested = include_nested;
    this->path_jaccard_window = context_jaccard_window;
    this->untangle_allele_traversals = untangle_traversals;
    this->keep_conflicted_genotypes = keep_conflicted;
    this->strict_conflict_checking = strict_conflicts;
    this->long_ref_contig = long_ref_contig;
    if (gbwt) {
        this->gbwt_reference_samples = gbwtgraph::parse_reference_samples_tag(*gbwt);
    }
    this->cluster_threshold = cluster_threshold;
    this->cluster_min_allele_len = cluster_min_allele_len;
    this->gbwt = gbwt;
    this->star_allele = star_allele;

    // the need to use nesting is due to a problem with omp tasks and shared state
    // which results in extremely high memory costs (ex. ~10x RAM for 2 threads vs. 1)
    omp_set_nested(1);
    omp_set_max_active_levels(3);

    // create the traversal finder
    map<string, const Alignment*> reads_by_name;
    path_trav_finder = unique_ptr<PathTraversalFinder>(new PathTraversalFinder(*graph));

    if (gbwt != nullptr) {
        gbwt_trav_finder = unique_ptr<GBWTTraversalFinder>(new GBWTTraversalFinder(*graph, *gbwt));
    }

    find_samples();
    declare_fields();
    vcf_writer.set_sample_names(vector<string>(sample_names.begin(), sample_names.end()));
    vcf_writer.set_contigs(reference_contigs(), true);

    // Use top-down processing only when star alleles are needed (requires context passing).
    // Otherwise use simpler flat processing which is more memory-efficient.
    if (star_allele) {
        cerr << "[vg deconstruct] Using top-down processing (star alleles enabled)" << endl;
        deconstruct_graph_top_down(snarl_manager);
    } else {
        cerr << "[vg deconstruct] Using flat processing" << endl;
        deconstruct_graph(snarl_manager);
    }

    vcf_writer.write_variants(cout, nesting_sites, graph);
}

}

