/**
 * \file
 * surjector.cpp: implements a class that surjects alignments onto paths
 */


#include "surjector.hpp"

#include "crash.hpp"
#include "sequence_complexity.hpp"
#include "alignment.hpp"
#include "utility.hpp"
#include "memoizing_graph.hpp"
#include "multipath_alignment_graph.hpp"
#include "reverse_graph.hpp"
#include "subpath_overlay.hpp"
#include "identity_overlay.hpp"

#include "algorithms/extract_connecting_graph.hpp"
#include "algorithms/prune_to_connecting_graph.hpp"
#include "algorithms/component.hpp"
#include "algorithms/nearest_offsets_in_paths.hpp"

#include "bdsg/hash_graph.hpp"

// #define debug_spliced_surject
// #define debug_anchored_surject
// #define debug_multipath_surject
// #define debug_constrictions
// #define debug_prune_unconnectable
// #define debug_filter_paths
// #define debug_validate_anchored_multipath_alignment
// #define debug_always_warn_on_too_long

namespace vg {

    template<>
    bool Surjector::get_is_secondary(const Alignment& aln);
    template<>
    bool Surjector::get_is_secondary(const multipath_alignment_t& aln);

using namespace std;
    
    Surjector::Surjector(const PathPositionHandleGraph* graph) : graph(graph), choose_band_padding(algorithms::pad_band_constant(1)) {
        if (!graph) {
            cerr << "error:[Surjector] Failed to provide a graph to the Surjector" << endl;
            exit(1);
        }
        
        // The AlignerClient doesn't set up our extra Aligner to start, so we have to do it.
        const GSSWAligner* aligner = get_regular_aligner();
        // The aligner score matrix is 5x5, so we need to make a 4x4 version again.
        int8_t* cut_matrix = (int8_t*) malloc(sizeof(int8_t) * 16);
        crash_unless(cut_matrix != nullptr);
        for (size_t i = 0, j = 0; i < 25; ++i) {
            if (i % 5 != 4 && i / 5 != 4) {
                // This entry is kept
                cut_matrix[j] = aligner->scorer->score_matrix[i];
                ++j;
            }
        }
        try {
            set_dp_alignment_scores(cut_matrix, aligner->scorer->gap_open, aligner->scorer->gap_extension, aligner->scorer->full_length_bonus);
        } catch (...) {
            free(cut_matrix);
            throw;
        }
        free(cut_matrix);
    }

    void Surjector::set_alignment_scores(const int8_t* score_matrix, int8_t gap_open, int8_t gap_extend, int8_t full_length_bonus) {
        // Set the scores for our main aligners
        AlignerClient::set_alignment_scores(score_matrix, gap_open, gap_extend, full_length_bonus);

        set_dp_alignment_scores(score_matrix, gap_open, gap_extend, full_length_bonus);
    }

    void Surjector::set_dp_alignment_scores(const int8_t* score_matrix, int8_t gap_open, int8_t gap_extend, int8_t full_length_bonus) {
        if (dp_gap_open_extra_cost != 0) {
            // We actually want to do DP with different scores.

            // Scale up the matrix by the scale.
            // We don't want to overflow the tiny score fields.
            int8_t min_in_score = std::numeric_limits<int8_t>::min() / dp_score_scale;
            int8_t max_in_score = std::numeric_limits<int8_t>::max() / dp_score_scale;
            int8_t* scaled_matrix = (int8_t*) malloc(sizeof(int8_t) * 16);
            crash_unless(scaled_matrix != nullptr);
            for (int i = 0; i < 16; i++) {
                if (score_matrix[i] > max_in_score || score_matrix[i] < min_in_score) {
                    free(scaled_matrix);
                    throw std::invalid_argument("Score value " + std::to_string(score_matrix[i]) + " is too large to scale; must be between" + std::to_string(min_in_score) + " and " + std::to_string(max_in_score));
                }
                if (i / 4 == i % 4 && score_matrix[i] < 0) {
                    // There's a negative value on the diagonal. Something is wrong.
                    free(scaled_matrix);
                    throw std::invalid_argument("Score value " + std::to_string(score_matrix[i]) + " is negative along scoring matrix diagonal");
                }
                scaled_matrix[i] = score_matrix[i] * dp_score_scale;
            }
            for (auto& score : {gap_open, gap_extend, full_length_bonus}) {
                // Check each non-matrix score 
                if (score > max_in_score || score < min_in_score) {
                    free(scaled_matrix);
                    throw std::invalid_argument("Score value " + std::to_string(score) + " is too large to scale; must be between" + std::to_string(min_in_score) + " and " + std::to_string(max_in_score));
                }
            }
            if (gap_open * dp_score_scale > std::numeric_limits<int8_t>::max() - dp_gap_open_extra_cost) {
                // We don't have room for the extra gap open penalty.
                throw std::invalid_argument("Gap open score value " + std::to_string(gap_open) + " is too large after scaling; reduce by at least " + std::to_string(std::max<int8_t>(dp_gap_open_extra_cost / dp_score_scale, (int8_t)1)));
            }

            // Apply the scores
            dp_aligner = std::unique_ptr<Aligner>(new Aligner(scaled_matrix, gap_open * dp_score_scale + dp_gap_open_extra_cost, gap_extend * dp_score_scale,
                                                              full_length_bonus * dp_score_scale, this->gc_content_estimate));
            
            // Get rid of the scaled matrix
            free(scaled_matrix);
        } else {
            // Don't have a separate DP aligner.
            dp_aligner.reset();
        }
        
    }


    // Drop old SA tags before building new ones.
    void Surjector::clear_diploid_sa(Alignment& aln) {
        if (!has_annotation(aln, "tags")) {
            return;
        }
        string tags = get_annotation<string>(aln, "tags");
        string retained;
        for (size_t start = 0; start < tags.size();) {
            size_t end = tags.find('\t', start);
            string tag = tags.substr(start, end == string::npos ? end : end - start);
            if (tag.compare(0, 3, "SA:") != 0) {
                if (!retained.empty()) retained += '\t';
                retained += tag;
            }
            if (end == string::npos) break;
            start = end + 1;
        }
        if (retained.empty()) clear_annotation(aln, "tags");
        else set_annotation(aln, "tags", retained);
    }

    vector<Surjector::DiploidCandidate> Surjector::diploid_candidates(
        const Alignment& source, const unordered_set<path_handle_t>& paths,
        bool allow_negative_scores, bool preserve_deletions) const {
        vector<DiploidCandidate> result;
        if (source.path().mapping_size() == 0) return result;
        vector<Alignment> surjected;
        vector<tuple<string, int64_t, bool>> positions;
        vector<vector<size_t>> groups;
        surject_internal(&source, nullptr, &surjected, nullptr, paths, positions,
                         allow_negative_scores, preserve_deletions, &groups);
        set_refpos(surjected, positions);
        if (annotate_with_graph_alignment) annotate_graph_cigar(surjected, source, positions);
        string source_path = source.path().SerializeAsString();
        for (const auto& group : groups) {
            if (surjected[group.front()].path().mapping_size() == 0) continue;
            DiploidCandidate candidate;
            candidate.source_path = source_path;
            candidate.pieces.reserve(group.size());
            candidate.positions.reserve(group.size());
            for (size_t index : group) {
                candidate.pieces.emplace_back(std::move(surjected[index]));
                candidate.positions.push_back(positions[index]);
            }
            result.emplace_back(std::move(candidate));
        }
        return result;
    }

    optional<int64_t> Surjector::diploid_pair_span(const Alignment& first, const Alignment& second,
                                                  int64_t maximum_fragment_length) const {
        if (maximum_fragment_length < 0) throw invalid_argument("maximum fragment length must be nonnegative");
        if (first.refpos_size() != 1 || second.refpos_size() != 1
            || first.path().mapping_size() == 0 || second.path().mapping_size() == 0) return nullopt;
        const auto& a = first.refpos(0);
        const auto& b = second.refpos(0);
        if (a.name().empty() || a.name() != b.name() || a.offset() < 0 || b.offset() < 0
            || a.is_reverse() == b.is_reverse()) return nullopt;
        const int64_t length1 = path_from_length(first.path());
        const int64_t length2 = path_from_length(second.path());
        if (length1 <= 0 || length2 <= 0
            || length1 > numeric_limits<int64_t>::max() - a.offset()
            || length2 > numeric_limits<int64_t>::max() - b.offset()) return nullopt;
        if (!graph->has_path(a.name())) return nullopt;
        const auto path_length = graph->get_path_length(graph->get_path_handle(a.name()));
        int64_t offset1 = a.offset(), offset2 = b.offset();
        const auto cigar1 = cigar_against_path(first, a.is_reverse(), offset1, path_length, 0);
        const auto cigar2 = cigar_against_path(second, b.is_reverse(), offset2, path_length, 0);
        const auto bounds1 = reference_bounds(offset1, cigar1);
        const auto bounds2 = reference_bounds(offset2, cigar2);
        if (bounds1.first < 0 || bounds2.first < 0
            || bounds1.first >= bounds1.second || bounds2.first >= bounds2.second) return nullopt;
        // Compare mapped 5-prime ends, permitting overlapping and contained mates.
        if ((!a.is_reverse() && bounds1.first >= bounds2.second)
            || (a.is_reverse() && bounds2.first >= bounds1.second)) return nullopt;
        const int64_t span = max(bounds1.second, bounds2.second) - min(bounds1.first, bounds2.first);
        if (maximum_fragment_length && span > maximum_fragment_length) return nullopt;
        return span;
    }

    double Surjector::score_diploid_pair(const Alignment& first, const Alignment& second,
                                         int64_t fragment_length,
                                         const DiploidPairingParameters& parameters) const {
        if (fragment_length <= 0) throw invalid_argument("fragment length must be positive");
        double score = static_cast<double>(first.score()) + second.score();
        if (parameters.fragment_model) {
            const auto& model = *parameters.fragment_model;
            if (!isfinite(model.mean) || model.mean < 0 || !isfinite(model.stddev) || model.stddev <= 0) {
                throw invalid_argument("fragment model requires a finite nonnegative mean and positive standard deviation");
            }
            const double log_base = get_aligner(!first.quality().empty() || !second.quality().empty())->scorer->get_log_base();
            if (!isfinite(log_base) || log_base <= 0) throw invalid_argument("invalid fragment score scale");
            const double deviation = (fragment_length - model.mean) / model.stddev;
            // Gaussian log-likelihood of the fragment length, converted to alignment
            // score units by dividing by log_base. The normalization term depends only
            // on the model's stdev, so it is the same for every pair and is omitted.
            score -= 0.5 * deviation * deviation / log_base;
            if (!isfinite(score)) throw invalid_argument("fragment score is not finite");
        }
        return score;
    }

    vector<Alignment> Surjector::surject_diploid(const vector<Alignment>& placements,
                                               const unordered_set<path_handle_t>& paths,
                                               bool allow_negative_scores,
                                               bool preserve_deletions) const {
        if (placements.empty()) {
            return {};
        }
        if (max_diploid_mapping_quality < 0 || max_diploid_mapping_quality > 254) {
            throw invalid_argument("diploid mapping quality cap must be between 0 and 254");
        }
        const Alignment* primary = nullptr;
        for (const auto& source : placements) {
            if (source.name().empty() || source.name() != placements.front().name()
                || source.sequence() != placements.front().sequence()
                || source.quality() != placements.front().quality()) {
                throw invalid_argument("diploid placements must share a name, sequence, and qualities");
            }
            if (source.has_fragment_prev() || source.has_fragment_next()) {
                throw invalid_argument("paired diploid placements are not supported yet");
            }
            if (source.supplementary_size() != 0 || is_supplementary(source)) {
                throw invalid_argument("mapper-provided supplementary diploid input is not supported yet");
            }
            if (source.mapping_quality() < 0 || source.mapping_quality() > 255) {
                throw invalid_argument("diploid input MAPQ must be between 0 and 255");
            }
            if (!source.is_secondary()) {
                if (primary) {
                    throw invalid_argument("diploid input must contain exactly one primary placement");
                }
                primary = &source;
            }
        }
        if (!primary) {
            throw invalid_argument("diploid input must contain exactly one primary placement");
        }

        // Keep each candidate's non-supplementary alignment together with its supplementary pieces.
        // Rank candidates using the score of their non-supplementary alignment;
        // supplementary pieces do not contribute to the candidate score.
        using Candidate = DiploidCandidate;
        vector<Candidate> candidates;
        auto better = [](const Candidate& a, const Candidate& b) {
            if (a.pieces.front().score() != b.pieces.front().score()) {
                return a.pieces.front().score() > b.pieces.front().score();
            }
            if (a.positions.front() != b.positions.front()) {
                return a.positions.front() < b.positions.front();
            }
            return a.source_path < b.source_path;
        };
        auto quality = [&](const vector<double>& scores) -> int32_t {
            if (scores.size() == 1) {
                return max_diploid_mapping_quality;
            }
            auto value = get_aligner(!primary->quality().empty())->mapq_calc
                ->compute_first_mapping_quality(scores, false);
            return max<int32_t>(0, min(max_diploid_mapping_quality, value));
        };
        // Surject the primary first, so if another placement has the same graph path,
        // the primary's copy is the one kept.
        vector<const Alignment*> ordered_sources{primary};
        for (const auto& source : placements) {
            if (&source != primary) {
                ordered_sources.push_back(&source);
            }
        }
        unordered_set<string> seen_paths;
        // Surject each distinct input placement, select its preferred candidate,
        // and assign haplotype quality.
        for (const auto* source_ptr : ordered_sources) {
            const auto& source = *source_ptr;
            if (source.path().mapping_size() == 0) {
                continue;
            }
            string source_path = source.path().SerializeAsString();
            if (!seen_paths.insert(source_path).second) {
                continue;
            }
            size_t first_candidate = candidates.size();
            auto projected = diploid_candidates(source, paths, allow_negative_scores, preserve_deletions);
            for (auto& candidate : projected) {
                candidates.emplace_back(std::move(candidate));
            }
            if (first_candidate == candidates.size()) {
                continue;
            }
            stable_sort(candidates.begin() + first_candidate, candidates.end(), better);
            // Compare candidates from this input placement to assign haplotype quality.
            vector<double> scores;
            for (size_t i = first_candidate; i < candidates.size(); ++i) {
                scores.push_back(candidates[i].pieces.front().score());
            }
            int32_t hq = quality(scores);
            candidates[first_candidate].preferred = true;
            for (size_t i = first_candidate; i < candidates.size(); ++i) {
                candidates[i].haplotype_quality = hq;
            }
        }
        if (candidates.empty()) {
            Alignment unmapped = make_null_alignment(*primary);
            unmapped.set_is_secondary(false);
            clear_annotation(unmapped, "diploid_haplotype_preferred");
            clear_annotation(unmapped, "diploid_haplotype_quality");
            clear_diploid_sa(unmapped);
            set_annotation(unmapped, "diploid_source_mapping_quality", primary->mapping_quality());
            // Represent unmapped output with the empty reference position expected by HTS output.
            vector<Alignment> output{std::move(unmapped)};
            set_refpos(output, {make_tuple(string(), int64_t(-1), false)});
            return output;
        }
        stable_sort(candidates.begin(), candidates.end(), better);
        // Compare candidates from all input placements to assign global mapping quality.
        vector<double> scores;
        for (const auto& candidate : candidates) {
            scores.push_back(candidate.pieces.front().score());
        }
        int32_t global_quality = quality(scores);
        if (primary->mapping_quality() != 255) {
            global_quality = min(global_quality, primary->mapping_quality());
        }
        vector<Alignment> output;
        for (size_t i = 0; i < candidates.size(); ++i) {
            auto& candidate = candidates[i];
            for (auto& aln : candidate.pieces) {
                aln.set_is_secondary(i != 0);
                aln.set_mapping_quality(global_quality);
                set_annotation(aln, "diploid_haplotype_preferred", candidate.preferred);
                set_annotation(aln, "diploid_haplotype_quality", candidate.haplotype_quality);
                set_annotation(aln, "diploid_source_mapping_quality", primary->mapping_quality());
                clear_diploid_sa(aln);
            }
            // Rebuild SA links within each candidate after final mapping qualities are set.
            add_SA_tag(candidate.pieces, candidate.positions, *graph, preserve_deletions);
            for (auto& aln : candidate.pieces) {
                output.emplace_back(std::move(aln));
            }
        }
        return output;
    }

    optional<int64_t> Surjector::diploid_fragment_length(const vector<DiploidPairResult>& candidates) const {
        if (candidates.empty() || !candidates.front().compatible) return nullopt;
        const auto& best = candidates.front();
        if (best.first.size() != 1 || best.second.size() != 1) return nullopt;
        for (const auto* mate : {&best.first.front(), &best.second.front()}) {
            const auto source_quality = get_annotation<double>(*mate, "diploid_source_mapping_quality");
            if (mate->mapping_quality() < min_diploid_fragment_mapping_quality
                || source_quality < min_diploid_fragment_mapping_quality || source_quality == 255) return nullopt;
        }
        return diploid_pair_span(best.first.front(), best.second.front(), 0);
    }

    vector<Surjector::DiploidPairResult> Surjector::surject_diploid_paired(
        const vector<pair<Alignment, Alignment>>& placements,
        const unordered_set<path_handle_t>& paths,
        const DiploidPairingParameters& parameters,
        bool allow_negative_scores, bool preserve_deletions) const {
        if (placements.empty()) return {};
        if (parameters.maximum_fragment_length < 0 || max_diploid_mapping_quality < 0
            || max_diploid_mapping_quality > 254) throw invalid_argument("invalid diploid pair quality or length limit");
        if (parameters.fragment_model) {
            const auto& model = *parameters.fragment_model;
            if (!isfinite(model.mean) || model.mean < 0 || !isfinite(model.stddev) || model.stddev <= 0) {
                throw invalid_argument("fragment model requires a finite nonnegative mean and positive standard deviation");
            }
        }
        size_t primary_pair_index = placements.size();
        for (size_t i = 0; i < placements.size(); ++i) {
            const auto& first = placements[i].first;
            const auto& second = placements[i].second;
            if (!first.has_fragment_next() || first.has_fragment_prev()
                || !second.has_fragment_prev() || second.has_fragment_next()
                || first.fragment_next().name() != second.name()
                || second.fragment_prev().name() != first.name()
                || first.is_secondary() != second.is_secondary()) {
                throw invalid_argument("diploid pairs require reciprocal mate-1/mate-2 links and consistent primary flags");
            }
            for (bool read1 : {true, false}) {
                const auto& source = read1 ? first : second;
                const auto& baseline = read1 ? placements.front().first : placements.front().second;
                if (source.name().empty() || source.name() != baseline.name()
                    || source.sequence() != baseline.sequence() || source.quality() != baseline.quality()
                    || source.mapping_quality() < 0 || source.mapping_quality() > 255
                    || source.supplementary_size() != 0 || is_supplementary(source)) {
                    throw invalid_argument("invalid or inconsistent diploid mate placements (supplementary input is unsupported)");
                }
            }
            if (!first.is_secondary()) {
                if (primary_pair_index != placements.size()) throw invalid_argument("multiple primary diploid pairs");
                primary_pair_index = i;
            }
        }
        if (primary_pair_index == placements.size()) throw invalid_argument("missing primary diploid pair");
        const auto& primary = placements[primary_pair_index];
        const auto* mapq_calc = get_aligner(!primary.first.quality().empty() || !primary.second.quality().empty())->mapq_calc.get();
        auto quality = [&](const vector<double>& scores) {
            return scores.size() == 1 ? max_diploid_mapping_quality
                : max<int32_t>(0, min(max_diploid_mapping_quality, mapq_calc->compute_first_mapping_quality(scores, false)));
        };

        // Own each projection once. Pair combinations store indices until final output,
        // so building/scoring combinations does not copy Alignment protobufs.
        struct SourcePairCandidates {
            size_t source_pair_index;
            vector<DiploidCandidate> first, second;
        };
        struct PairIndices {
            size_t source, first, second;
            double score;
            int32_t haplotype_quality = 0;
            bool preferred = false;
        };
        vector<SourcePairCandidates> sources;
        vector<PairIndices> pairs;
        optional<PairIndices> fallback;
        auto mate_precedes = [](const DiploidCandidate& a, const DiploidCandidate& b) {
            if (a.positions.front() != b.positions.front()) return a.positions.front() < b.positions.front();
            return a.source_path < b.source_path;
        };
        auto better_pair = [&](const PairIndices& a, const PairIndices& b) {
            if (a.score != b.score) return a.score > b.score;
            const auto& af = sources[a.source].first[a.first];
            const auto& bf = sources[b.source].first[b.first];
            if (mate_precedes(af, bf)) return true;
            if (mate_precedes(bf, af)) return false;
            return mate_precedes(sources[a.source].second[a.second], sources[b.source].second[b.second]);
        };
        auto project = [&](const Alignment& source) {
            auto result = diploid_candidates(source, paths, allow_negative_scores, preserve_deletions);
            if (result.empty()) {
                DiploidCandidate unmapped;
                unmapped.source_path = source.path().SerializeAsString();
                unmapped.pieces.push_back(make_null_alignment(source));
                unmapped.positions.emplace_back("", -1, false);
                set_refpos(unmapped.pieces, unmapped.positions);
                result.emplace_back(std::move(unmapped));
            }
            return result;
        };
        vector<size_t> input_order{primary_pair_index};
        for (size_t i = 0; i < placements.size(); ++i) if (i != primary_pair_index) input_order.push_back(i);
        unordered_set<string> seen_pairs;
        for (size_t source_pair_index : input_order) {
            const auto& source = placements[source_pair_index];
            string first_key = source.first.path().SerializeAsString();
            string key = to_string(first_key.size()) + ":" + first_key + source.second.path().SerializeAsString();
            if (!seen_pairs.insert(std::move(key)).second) continue;
            const size_t source_index = sources.size();
            sources.push_back({source_pair_index, project(source.first), project(source.second)});
            const auto& projected = sources.back();
            auto best_mate = [&](const vector<DiploidCandidate>& candidates) {
                size_t best = 0;
                for (size_t i = 1; i < candidates.size(); ++i) {
                    const auto& a = candidates[i].pieces.front();
                    const auto& b = candidates[best].pieces.front();
                    // Never choose an unmapped candidate over a mapped negative-score one.
                    const bool mapped_a = a.path().mapping_size() != 0;
                    const bool mapped_b = b.path().mapping_size() != 0;
                    if (mapped_a != mapped_b ? mapped_a :
                        (a.score() > b.score() || (a.score() == b.score()
                         && mate_precedes(candidates[i], candidates[best])))) best = i;
                }
                return best;
            };
            const size_t best1 = best_mate(projected.first), best2 = best_mate(projected.second);
            PairIndices independent{source_index, best1, best2,
                static_cast<double>(projected.first[best1].pieces.front().score()) + projected.second[best2].pieces.front().score()};
            auto mapped_mates = [&](const PairIndices& pair) {
                const auto& source = sources[pair.source];
                return int(source.first[pair.first].pieces.front().path().mapping_size() != 0)
                     + int(source.second[pair.second].pieces.front().path().mapping_size() != 0);
            };
            if (!fallback || mapped_mates(independent) > mapped_mates(*fallback)
                || (mapped_mates(independent) == mapped_mates(*fallback) && better_pair(independent, *fallback))) {
                fallback = independent;
            }

            // Only visit combinations on the same path with opposite orientation.
            // Positional compatibility and the distance limit are checked before scoring.
            unordered_map<pair<string, bool>, vector<size_t>> second_by_path;
            for (size_t j = 0; j < projected.second.size(); ++j) {
                const auto& aln = projected.second[j].pieces.front();
                if (aln.path().mapping_size()) {
                    const auto& pos = aln.refpos(0);
                    second_by_path[{pos.name(), pos.is_reverse()}].push_back(j);
                }
            }
            const size_t begin = pairs.size();
            for (size_t i = 0; i < projected.first.size(); ++i) {
                const auto& first = projected.first[i].pieces.front();
                if (!first.path().mapping_size()) continue;
                const auto& pos = first.refpos(0);
                auto found = second_by_path.find({pos.name(), !pos.is_reverse()});
                if (found == second_by_path.end()) continue;
                for (size_t j : found->second) {
                    const auto& second = projected.second[j].pieces.front();
                    auto span = diploid_pair_span(first, second, parameters.maximum_fragment_length);
                    if (!span) continue;
                    pairs.push_back({source_index, i, j, score_diploid_pair(first, second, *span, parameters)});
                }
            }
            if (pairs.size() != begin) {
                size_t best = begin;
                vector<double> scores;
                for (size_t i = begin; i < pairs.size(); ++i) {
                    if (better_pair(pairs[i], pairs[best])) best = i;
                }
                scores.push_back(pairs[best].score);
                for (size_t i = begin; i < pairs.size(); ++i) if (i != best) scores.push_back(pairs[i].score);
                const int32_t hq = quality(scores);
                for (size_t i = begin; i < pairs.size(); ++i) pairs[i].haplotype_quality = hq;
                pairs[best].preferred = true;
            }
        }
        const bool compatible = !pairs.empty();
        int32_t global_quality = 0;
        if (compatible) {
            stable_sort(pairs.begin(), pairs.end(), better_pair);
            vector<double> scores;
            for (const auto& pair : pairs) scores.push_back(pair.score);
            global_quality = quality(scores);
        } else {
            pairs.push_back(*fallback);
        }

        vector<DiploidPairResult> output;
        output.reserve(pairs.size());
        for (const auto& selected : pairs) {
            const auto& source = sources[selected.source];
            const auto& first = source.first[selected.first];
            const auto& second = source.second[selected.second];
            DiploidPairResult result;
            result.source_pair_index = source.source_pair_index;
            result.score = selected.score;
            result.compatible = compatible;
            result.first = first.pieces;
            result.second = second.pieces;
            const bool secondary = !output.empty();
            auto annotate_mate = [&](vector<Alignment>& pieces,
                                     const vector<tuple<string, int64_t, bool>>& positions,
                                     const Alignment& original_primary, const Alignment& mate, bool read1) {
                int32_t mapq = global_quality;
                if (original_primary.mapping_quality() != 255) mapq = min(mapq, original_primary.mapping_quality());
                for (auto& aln : pieces) {
                    aln.set_is_secondary(secondary);
                    aln.set_mapping_quality(mapq);
                    aln.set_read_paired(true);
                    aln.clear_fragment_prev();
                    aln.clear_fragment_next();
                    auto* partner = read1 ? aln.mutable_fragment_next() : aln.mutable_fragment_prev();
                    partner->set_name(mate.name());
                    *partner->add_refpos() = mate.refpos(0);
                    set_annotation(aln, "proper_pair", compatible);
                    set_annotation(aln, "diploid_source_mapping_quality", original_primary.mapping_quality());
                    clear_annotation(aln, "mate_info");
                    if (is_supplementary(aln)) {
                        const auto& pos = mate.refpos(0);
                        set_annotation(aln, "mate_info", mate_info(pos.name(), pos.offset(), pos.is_reverse(), !read1));
                    }
                    clear_diploid_sa(aln);
                    if (compatible) {
                        set_annotation(aln, "diploid_haplotype_preferred", selected.preferred);
                        set_annotation(aln, "diploid_haplotype_quality", selected.haplotype_quality);
                    } else {
                        clear_annotation(aln, "diploid_haplotype_preferred");
                        clear_annotation(aln, "diploid_haplotype_quality");
                    }
                }
                add_SA_tag(pieces, positions, *graph, preserve_deletions);
            };
            annotate_mate(result.first, first.positions, primary.first, second.pieces.front(), true);
            annotate_mate(result.second, second.positions, primary.second, first.pieces.front(), false);
            output.emplace_back(std::move(result));
        }
        return output;
    }

    vector<Alignment> Surjector::surject(const Alignment& source, const unordered_set<path_handle_t>& paths,
                                         bool allow_negative_scores, bool preserve_deletions) const {
    
        // Allocate the annotation info
        vector<tuple<string, int64_t, bool>> positions;
        
        // Do the surjection
        vector<Alignment> surjected = surject(source, paths, positions, allow_negative_scores, preserve_deletions);
        
        set_refpos(surjected, positions);
    
        return surjected;
    }

    vector<Alignment> Surjector::surject(const Alignment& source, const unordered_set<path_handle_t>& paths,
                                         vector<tuple<string, int64_t, bool>>& positions_out, bool allow_negative_scores,
                                         bool preserve_deletions) const {

        vector<Alignment> surjected;

        if (source.supplementary_size() == 0 || !report_supplementary) {
            // no supplementaries or not interested in supplementaries, we only need to worry about the primary
            surject_internal(&source, nullptr, &surjected, nullptr, paths, positions_out,
                             allow_negative_scores, preserve_deletions);
        }
        else {
            // the mapper identified supplementaries

            auto hard_clipped_alns = generate_hard_clipped_alignments(source);
            
            for (const auto& clipped : hard_clipped_alns) {
                
                // do the surjection
                vector<Alignment> clipped_surjected;
                vector<tuple<string, int64_t, bool>> clipped_positions_out;
                surject_internal(&get<0>(clipped), nullptr, &clipped_surjected, nullptr, paths, clipped_positions_out,
                                 allow_negative_scores, preserve_deletions);
                
                
                restore_hard_clips(clipped_surjected, source, get<1>(clipped), get<2>(clipped));
                
#ifdef debug_anchored_surject
                cerr << "after restoring soft-clips:" << endl;
                for (const auto& surj : clipped_surjected) {
                    cerr << pb2json(surj) << endl;
                }
#endif
                for (size_t j = 0; j < clipped_surjected.size(); ++j) {
                    surjected.emplace_back(std::move(clipped_surjected[j]));
                    positions_out.emplace_back(std::move(clipped_positions_out[j]));
                }
            }
        }

        add_SA_tag(surjected, positions_out, *graph, preserve_deletions);

#ifdef debug_anchored_surject
        cerr << "added SA tags (if any):" << endl;
        for (size_t i = 0; i < surjected.size(); ++i) {
            const auto& surj = surjected[i];
            cerr << '\t' << i << ": ";
            if (has_annotation(surj, "tags")) {
                cerr << get_annotation<string>(surj, "tags");
            }
            else {
                cerr << "(none)";
            }
            cerr << endl;
        }
#endif


        if (annotate_with_graph_alignment) {
            annotate_graph_cigar(surjected, source, positions_out);
        }

        return surjected;
    }

    vector<multipath_alignment_t> Surjector::surject(const multipath_alignment_t& source, const unordered_set<path_handle_t>& paths,
                                                     vector<tuple<string, int64_t, bool>>& positions_out,
                                                     bool allow_negative_scores, bool preserve_deletions) const {

        vector<multipath_alignment_t> surjected;
        surject_internal(nullptr, &source, nullptr, &surjected, paths, positions_out,
                         allow_negative_scores, preserve_deletions);
        
        add_SA_tag(surjected, positions_out, *graph, preserve_deletions);

        if (annotate_with_graph_alignment) {
            annotate_graph_cigar(surjected, source, positions_out);
        }

        return surjected;
    }

    void Surjector::set_refpos(vector<Alignment>& alns, const vector<tuple<string, int64_t, bool>>& positions) const {
        for (size_t i = 0; i < alns.size(); ++i) {
            // Pack all the position info into the refpos field
            alns[i].clear_refpos();
            auto* pos = alns[i].add_refpos();
            pos->set_name(get<0>(positions[i]));
            pos->set_offset(get<1>(positions[i]));
            pos->set_is_reverse(get<2>(positions[i]));
        }
    }

    void Surjector::surject_internal(const Alignment* source_aln, const multipath_alignment_t* source_mp_aln,
                                     vector<Alignment>* alns_out, vector<multipath_alignment_t>* mp_alns_out,
                                     const unordered_set<path_handle_t>& paths,
                                     vector<tuple<string, int64_t, bool>>& positions_out,
                                     bool allow_negative_scores, bool preserve_deletions,
                                     vector<vector<size_t>>* candidate_groups) const {

        assert(!candidate_groups || (source_aln && candidate_groups->empty()));
        // we need one and only one data type: Alignment or multipath_alignment_t
        assert(!(source_aln && source_mp_aln));
        assert((source_aln && alns_out) || (source_mp_aln && mp_alns_out));
            
#ifdef debug_anchored_surject
        cerr << "surjecting alignment ";
        if (source_mp_aln) {
            cerr << "with " << source_mp_aln->subpath_size() << " subpaths " << debug_string(*source_mp_aln);
        }
        else {
            cerr << pb2json(*source_aln);
        }
        cerr << " onto ";
        if (paths.size() > 100) {
            cerr << paths.size() << " paths";
        } else {
            cerr << "paths ";
            for (const path_handle_t& path : paths) {
                cerr << graph->get_path_name(path) << " ";
            }
        }
        cerr << endl;
#endif
                
        if (source_aln && source_aln->path().mapping_size() != 0) {
            // The read is mapped. Check the input alignment for basic
            // consistency. If the sequence and the graph path don't agree
            // about the read length, something is very wrong with the input.
            size_t source_to_length = path_to_length(source_aln->path());
            if (source_aln->sequence().size() != source_to_length) {
                cerr << "error[Surjector::surject]: read " << source_aln->name() << " has "
                << source_aln->sequence().size() << " sequence bases but an input alignment that aligns "
                << source_to_length << " bases instead. This is invalid and uninterpretable; check your mapper." << endl;
                cerr << "error[Surjector::surject]: offending alignemnt: " << pb2json(*source_aln) << endl; 
                exit(1);
            }
        }        
        
        // do we need to simplify a complicated multipath alignment?
        multipath_alignment_t simplified_source_mp_aln;
        // TODO: magic number
        if (source_mp_aln && source_mp_aln->subpath_size() > 8 * source_mp_aln->sequence().size()) {
            // the multipath alignment seems to have a very complex topology, we'll simplify it before
            // generating a whole bunch of low-quality anchors
            
            // it's hard to know how much we need to prune to tame this thing, so we try tighter and tighter thresholds
            int32_t diff = max<int32_t>(optimal_alignment_score(*source_mp_aln), 0);
            do {
                diff /= 2;
                
                // copy the const alignment so we can modify it
                simplified_source_mp_aln = *source_mp_aln;
                remove_low_scoring_sections(simplified_source_mp_aln, diff);
                
#ifdef debug_anchored_surject
                cerr << "simplified complicated multipath alignment from " << source_mp_aln->subpath_size() << " to " << simplified_source_mp_aln.subpath_size() << " subpaths using score diff " << diff << endl;
#endif
                
            } while (diff > 1 && simplified_source_mp_aln.subpath_size() > 8 * source_mp_aln->sequence().size());
            
            source_mp_aln = &simplified_source_mp_aln;
        }
        
        // make an overlay that will memoize the results of some expensive XG operations
        MemoizingGraph memoizing_graph(graph);
        
        // get the chunks of the aligned path that overlap the ref path
        unordered_map<pair<path_handle_t, bool>, vector<tuple<size_t, size_t, int32_t>>> connections;
        auto path_overlapping_anchors = source_aln ? extract_overlapping_paths(&memoizing_graph, *source_aln, paths)
                                                   : extract_overlapping_paths(&memoizing_graph, *source_mp_aln,
                                                                               paths, connections);
        
        if (source_mp_aln) {
            // the multipath alignment anchor algorithm can produce redundant paths if
            // the alignment's graph is not parsimonious, so we filter the shorter ones out
            for (pair<const pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>& path_chunk_record : path_overlapping_anchors) {
                filter_redundant_path_chunks(path_chunk_record.first.second, path_chunk_record.second.first, path_chunk_record.second.second,
                                             connections[path_chunk_record.first]);
            }
        }
        
#ifdef debug_anchored_surject
        cerr << "got path overlapping segments" << endl;
        for (const auto& surjection_record : path_overlapping_anchors) {
            cerr << "path " << graph->get_path_name(surjection_record.first.first) << ", rev? " << surjection_record.first.second << endl;
            
            for (size_t i = 0; i < surjection_record.second.first.size(); ++i) {
                auto& anchor = surjection_record.second.first[i];
                if (source_aln) {
                    cerr << "\tread[" << (anchor.first.first - source_aln->sequence().begin()) << ":" << (anchor.first.second - source_aln->sequence().begin()) << "] : ";
                }
                else {
                    cerr << "\tread[" << (anchor.first.first - source_mp_aln->sequence().begin()) << ":" << (anchor.first.second - source_mp_aln->sequence().begin()) << "] : ";
                }
                for (auto iter = anchor.first.first; iter != anchor.first.second; iter++) {
                    cerr << *iter;
                }
                cerr << endl;
                cerr << "\tpath interval " << graph->get_position_of_step(surjection_record.second.second[i].first) << " - " << graph->get_position_of_step(surjection_record.second.second[i].second) << endl;
                cerr << "\t" << debug_string(anchor.second) << endl;
            }
            if (connections.count(surjection_record.first)) {
                cerr << "\tconnections" << endl;
                for (const auto& connection : connections[surjection_record.first]) {
                    cerr << "\t\t" << get<0>(connection) << " -> " << get<1>(connection) << " (" << get<2>(connection) << ")" << endl;
                }
            }
        }
#endif
        
        // Read mapper-declared tail lengths.
        // Missing annotations are interpreted as zero.
        // TODO: What if a tail length is negative, NaN or huge? Casting it to size_t is undefined.
        // TODO: The multipath branch casts the annotation pointer without
        // checking its type, so a null or bool annotation is read as a double.
        // get_annotation<double>() checks the type.
        size_t left_tail_length = 0, right_tail_length = 0;
        if (source_aln) {
            if (has_annotation(*source_aln, "left_tail_length")) {
                left_tail_length = static_cast<size_t>(get_annotation<double>(*source_aln, "left_tail_length"));
            }
            if (has_annotation(*source_aln, "right_tail_length")) {
                right_tail_length = static_cast<size_t>(get_annotation<double>(*source_aln, "right_tail_length"));
            }
        }
        else {
            if (source_mp_aln->has_annotation("left_tail_length")) {
                left_tail_length = static_cast<size_t>(*((const double*) source_mp_aln->get_annotation("left_tail_length").second));
            }
            if (source_mp_aln->has_annotation("right_tail_length")) {
                right_tail_length = static_cast<size_t>(*((const double*) source_mp_aln->get_annotation("right_tail_length").second));
            }
        }
        // TODO: Pruning compacts each path's chunks but leaves connections
        // pointing at the old chunk indexes. Do spliced surjections then follow
        // connections to the wrong chunks, or past the end?
        for (auto it = path_overlapping_anchors.begin(); it != path_overlapping_anchors.end(); ++it) {
            prune_and_trim_anchors(source_aln ? source_aln->sequence() : source_mp_aln->sequence(),
                                   it->second.first, it->second.second,
                                   left_tail_length, right_tail_length);
        }
        
        // the surjected alignment for each path we overlapped
        unordered_map<pair<path_handle_t, bool>, vector<pair<Alignment, pair<step_handle_t, step_handle_t>>>> aln_surjections;
        unordered_map<pair<path_handle_t, bool>, vector<pair<multipath_alignment_t, pair<step_handle_t, step_handle_t>>>> mp_aln_surjections;
        for (pair<const pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>& surj_record : path_overlapping_anchors) {
            
            // to hold the path interval that corresponds to the path we surject to
            if (!preserve_deletions && source_aln) {
                // unspliced GAM -> GAM surjection
                auto surjections = realigning_surject(&memoizing_graph, *source_aln, surj_record.first.first, surj_record.first.second,
                                                      surj_record.second.first, surj_record.second.second, allow_negative_scores);
                // get rid of unmapped
                surjections.resize(remove_if(surjections.begin(), surjections.end(),
                                             [](const decltype(surjections)::value_type& surj) {
                    return surj.first.path().mapping_size() == 0;
                }) - surjections.begin());
                
                if (!surjections.empty()) {
                    choose_primary(surjections);
                    aln_surjections[surj_record.first] = std::move(surjections);
                }
            }
            else if (source_aln) {
                // spliced GAM -> GAM surjection
                auto surjections = spliced_surject(&memoizing_graph, source_aln->sequence(), source_aln->quality(),
                                                   source_aln->mapping_quality(), surj_record.first.first, surj_record.first.second,
                                                   surj_record.second.first, surj_record.second.second,
                                                   connections[surj_record.first],
                                                   allow_negative_scores, preserve_deletions);

                // get rid of unmapped
                surjections.resize(remove_if(surjections.begin(), surjections.end(),
                                             [](const decltype(surjections)::value_type& surj) {
                    return surj.first.subpath_size() == 0;
                }) - surjections.begin());
                
                if (!surjections.empty()) {
                    // this internal method is written for multipath alignments, so we need to convert to standard alignments
                    for (const auto& surjection : surjections) {
                        aln_surjections[surj_record.first].emplace_back(Alignment(), surjection.second);
                        optimal_alignment(surjection.first, aln_surjections[surj_record.first].back().first, allow_negative_scores);
                        transfer_read_metadata(*source_aln, aln_surjections[surj_record.first].back().first);
                    }
                    choose_primary(aln_surjections[surj_record.first]);
                }

            }
            else {
                // surjecting a multipath alignment (they always use the spliced pathway even if not
                // doing spliced alignment)
                auto surjections = spliced_surject(&memoizing_graph, source_mp_aln->sequence(),
                                                   source_mp_aln->quality(), source_mp_aln->mapping_quality(),
                                                   surj_record.first.first, surj_record.first.second,
                                                   surj_record.second.first, surj_record.second.second,
                                                   connections[surj_record.first],
                                                   allow_negative_scores, preserve_deletions);
                
                // get rid of unmapped
                surjections.resize(remove_if(surjections.begin(), surjections.end(),
                                             [](const decltype(surjections)::value_type& surj) {
                    return surj.first.subpath_size() == 0;
                }) - surjections.begin());
                
                if (!surjections.empty()) {
                    // the surjection was a success
                    
                    // copy over annotations
                    // TODO: also redundantly copies over sequence and quality
                    for (auto& surjection : surjections) {
                        transfer_read_metadata(*source_mp_aln, surjection.first);
                    }
                    choose_primary(surjections);
                    
                    // record the result for this path
                    mp_aln_surjections[surj_record.first] = std::move(surjections);
                }
            }
        }
        
        // in case we didn't overlap any paths, add a sentinel so the following code still executes correctly
        if (aln_surjections.empty() && mp_aln_surjections.empty()) {
            // this surjection didn't get aligned
            
            positions_out.emplace_back("", -1, false);

            if (source_mp_aln) {
                mp_alns_out->emplace_back(make_null_mp_alignment(source_mp_aln->sequence(), source_mp_aln->quality()));
                // copy over annotations
                // TODO: also redundantly copies over sequence and quality
                transfer_read_metadata(*source_mp_aln, mp_alns_out->back());
                if (annotate_off_reference_pos && source_mp_aln->subpath_size() != 0) {
                    // annotate with the closest ref pos
                    auto nearest = nearest_ref_pos(*source_mp_aln, &memoizing_graph, paths);
                    if (!get<0>(nearest).empty()) {
                        stringstream strm;
                        // note: we assign to the base before the insertion by not adding 1 to make 1-based
                        strm << get<0>(nearest) << ':' << get<1>(nearest) << (get<2>(nearest) ? '-' : '+') << ',' << (get<4>(nearest) ? '<' : '>') << get<3>(nearest) << ',' << source_mp_aln->mapping_quality();
                        mp_alns_out->back().set_annotation("nearest_ref_pos", strm.str());
                    }
                }
            }
            else {
                // We already constrained source_aln and alns_out to both be set if source_mp_aln is unset.
                // But g++ 11.4 will warn that it thinks alns_out can be null here.
                // Advise it that it can't.
                // TODO: There's not a good way to actually silence a
                // particular warning; we want to convince the compiler this
                // can't happen without actually generating any code.
#if __cplusplus >= 202302L
                [[assume(alns_out)]];
#elif __GNUC__ >= 13
                __attribute__((__assume__(alns_out)));
#elif defined(__clang__)
                __builtin_assume(alns_out);
#else
                if (!alns_out) {
                    __builtin_unreachable();
                }
#endif
                
                alns_out->emplace_back(make_null_alignment(*source_aln));
                if (annotate_off_reference_pos && source_aln->path().mapping_size() != 0) {
                    // annotate with the closest ref pos
                    // TODO: repetitive
                    auto nearest = nearest_ref_pos(*source_aln, &memoizing_graph, paths);
                    if (!get<0>(nearest).empty()) {
                        stringstream strm;
                        // note: we assign to the base before the insertion by not adding 1 to make 1-based
                        strm << get<0>(nearest) << ':' << get<1>(nearest) << (get<2>(nearest) ? '-' : '+') << ',' << (get<4>(nearest) ? '<' : '>') << get<3>(nearest) << ',' << source_aln->mapping_quality();
                        set_annotation<string>(alns_out->back(), "nearest_ref_pos", strm.str());
                    }
                }
            }
            return;
        }
        
        string annotation_string;
        if (annotate_with_all_path_scores) {
            if (source_aln) {
                annotation_string = path_score_annotations(aln_surjections);
            }
            else {
                annotation_string = path_score_annotations(mp_aln_surjections);
            }
        }
        
        // choose which path strands we will output
        vector<pair<path_handle_t, bool>> strands_to_output;
        if (multimap_to_all_paths || candidate_groups) {
            vector<tuple<int32_t, path_handle_t, bool>> path_strands;
            if (source_aln) {
                // give each path strand the alignment score if it is primary or 0 if it is supplementary (to deprioritize)
                for (const auto& strand_surjections : aln_surjections) {
                    bool all_supplementary = false;
                    for (const auto& surjection : strand_surjections.second) {
                        if (!is_supplementary(surjection.first)) {
                            all_supplementary = false;
                            path_strands.emplace_back(surjection.first.score(),
                                                      strand_surjections.first.first, strand_surjections.first.second);
                            break;
                        }
                    }
                    if (all_supplementary) {
                        path_strands.emplace_back(0, strand_surjections.first.first, strand_surjections.first.second);
                    }
                }
            }
            else {
                // give each path strand the primary alignment score if it is primary or 0 if it is supplementary (to deprioritize)
                for (const auto& strand_surjections : mp_aln_surjections) {
                    bool all_supplementary = false;
                    for (const auto& surjection : strand_surjections.second) {
                        if (!is_supplementary(surjection.first)) {
                            all_supplementary = false;
                            path_strands.emplace_back(optimal_alignment_score(surjection.first, allow_negative_scores),
                                                      strand_surjections.first.first, strand_surjections.first.second);
                            break;
                        }
                    }
                    if (all_supplementary) {
                        path_strands.emplace_back(0, strand_surjections.first.first, strand_surjections.first.second);
                    };
                }
            }
            sort(path_strands.begin(), path_strands.end(), greater<decltype(path_strands)::value_type>());
            for (const auto& path_strand : path_strands) {
                strands_to_output.emplace_back(get<1>(path_strand), get<2>(path_strand));
            }
        }
        else if (!report_supplementary) {
            // choose which path surjection was best
            pair<path_handle_t, bool> best_path_strand;
            if (source_aln) {
                best_path_strand = choose_primary_strand(aln_surjections);
            }
            else {
                best_path_strand = choose_primary_strand(mp_aln_surjections);
            }
            strands_to_output.emplace_back(best_path_strand);
        }
        else {
            // choose a set of strands to output and one strand to be the primary strand
            if (source_aln) {
                strands_to_output = std::move(supplementary_cover(aln_surjections));
                for (size_t i = 1; i < strands_to_output.size(); ++i) {
                    for (auto& surjection : aln_surjections[strands_to_output[i]]) {
                        if (!get_is_secondary(surjection.first)) {
                            set_annotation<bool>(surjection.first, "supplementary", true);
                        }
                    }
                }
            }
            else {
                strands_to_output = std::move(supplementary_cover(mp_aln_surjections));
                for (size_t i = 1; i < strands_to_output.size(); ++i) {
                    for (auto& surjection : mp_aln_surjections[strands_to_output[i]]) {
                        if (!get_is_secondary(surjection.first)) {
                            surjection.first.set_annotation("supplementary", true);
                        }
                    }
                }
            }
#ifdef debug_anchored_surject
            cerr << "constructed read cover of primary/supplementaries containing strands:" << endl;
            for (auto strand : strands_to_output) {
                cerr << "\t" << graph->get_path_name(strand.first) << (strand.second ? "-" : "+") << endl;
            }
#endif
        }
        
        for (size_t i = 0; i < strands_to_output.size(); ++i) {
            const auto& path_strand = strands_to_output[i];
            
            // find the position along the path
            size_t num_suppls = source_aln ? aln_surjections[path_strand].size() : mp_aln_surjections[path_strand].size();
            size_t strand_group = candidate_groups ? candidate_groups->size() : 0;
            for (size_t j = 0; j < num_suppls; ++j) {
                
                // retrieve the first/last positions of the best alignment and the corresponding
                // path range
                pair<step_handle_t, step_handle_t> path_range;
                pos_t initial_pos, final_pos;
                if (source_aln) {
                    auto& surjection = aln_surjections[path_strand][j];
                    initial_pos = initial_position(surjection.first.path());
                    final_pos = final_position(surjection.first.path());
                    path_range = surjection.second;
                    alns_out->emplace_back(std::move(surjection.first));
                    if (candidate_groups) {
                        size_t index = alns_out->size() - 1;
                        if (j == 0 || !is_supplementary(alns_out->back())) {
                            candidate_groups->push_back({index});
                        } else {
                            candidate_groups->at(strand_group).push_back(index);
                        }
                    }

                    
                    if (source_aln->is_secondary() || (i != 0 && !is_supplementary(alns_out->back()))) {
                        alns_out->back().set_is_secondary(true);
                    }
                    
                    if (annotate_with_all_path_scores) {
                        set_annotation(alns_out->back(), "all_scores", annotation_string);
                    }
                }
                else {
                    auto& surjection = mp_aln_surjections[path_strand][j];
                    initial_pos = initial_position(surjection.first.subpath().front().path());
                    final_pos = final_position(surjection.first.subpath().back().path());
                    path_range = surjection.second;
                    mp_alns_out->emplace_back(std::move(surjection.first));
                    
                    if (get_is_secondary(*source_mp_aln)
                        || (i != 0 && !is_supplementary(mp_alns_out->back()))) {
                        mp_alns_out->back().set_annotation("secondary", true);
                    }
                    
                    if (annotate_with_all_path_scores) {
                        mp_alns_out->back().set_annotation("all_scores", annotation_string);
                    }
#ifdef debug_anchored_surject
                    cerr << "outputting surjected mp aln: " << debug_string(mp_alns_out->back()) << endl;
#endif
                }
                
                // use this info to set the path position
                positions_out.emplace_back();
                set_path_position(&memoizing_graph, initial_pos, final_pos, path_range.first, path_range.second,
                                  path_strand.second, get<0>(positions_out.back()), get<1>(positions_out.back()),
                                  get<2>(positions_out.back()));
                
#ifdef debug_anchored_surject
                cerr << "chose path " << get<0>(positions_out.back()) << " at position " << get<1>(positions_out.back()) << (get<2>(positions_out.back()) ? "-" : "+") << endl;
#endif
            }
        }
    }

    vector<vector<size_t>> Surjector::reverse_adjacencies(const vector<vector<size_t>>& adj) const {
        // make a reverse adjacency list
        vector<vector<size_t>> rev_adj(adj.size());
        for (size_t i = 0; i < adj.size(); ++i) {
            for (size_t j : adj[i]) {
                rev_adj[j].push_back(i);
            }
        }
        return rev_adj;
    }

    vector<size_t> Surjector::connected_components(const vector<vector<size_t>>& adj, const vector<vector<size_t>>& rev_adj,
                                                   size_t* num_comps_out) const {
        
        // DFS to find connected components
        vector<bool> enqueued(adj.size(), false);
        vector<size_t> comps(adj.size());
        size_t curr_comp = 0;
        for (size_t i = 0; i < adj.size(); ++i) {
            if (!enqueued[i]) {
                vector<size_t> stack(1, i);
                enqueued[i] = true;
                while (!stack.empty()) {
                    size_t here = stack.back();
                    stack.pop_back();
                    comps[here] = curr_comp;
                    for (const vector<vector<size_t>>* adj_list : {&adj, &rev_adj}) {
                        for (size_t j : (*adj_list)[here]) {
                            if (!enqueued[j]) {
                                stack.push_back(j);
                                enqueued[j] = true;
                            }
                        }
                    }
                    
                }
                
                curr_comp += 1;
            }
        }
        
        if (num_comps_out) {
            *num_comps_out = curr_comp;
        }
        
        return comps;
    }

    vector<vector<size_t>> Surjector::transitive_reduction(const vector<vector<size_t>>& adj) const {
        
        // by construction the graph here has edges in topological order
        
        vector<vector<size_t>> reduction(adj.size());
        
        for (size_t i = 0; i < adj.size(); ++i) {
            
            const vector<size_t>& edges = adj[i];
            
            if (edges.size() == 1) {
                // optimization: a single edge out can never be transitive
                reduction[i].push_back(edges[0]);
                continue;
            }
            
            vector<bool> traversed(adj.size() - i, false);
            
            for (size_t j = 0; j < edges.size(); j++) {
                
                size_t edge = edges[j];
                if (traversed[edge - i]) {
                    // we can reach the target of this edge by another path, so it is transitive
                    continue;
                }
                
                // this edge reaches a target we haven't traversed to yet, so it can't be transitive
                reduction[i].push_back(edge);
                
                // DFS to mark all reachable nodes from this edge
                vector<size_t> stack(1, edge);
                traversed[edge - i] = true;
                while (!stack.empty()) {
                    size_t idx = stack.back();
                    stack.pop_back();
                    for (size_t k : adj[idx]) {
                        if (!traversed[k - i]) {
                            stack.push_back(k);
                            traversed[k - i] = true;
                        }
                    }
                }
            }
            
            
        }
        
        return reduction;
    }

    vector<vector<size_t>> Surjector::remove_dominated_chunks(const string& src_sequence,
                                                              const vector<vector<size_t>>& adj,
                                                              vector<path_chunk_t>& path_chunks,
                                                              vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                                              vector<tuple<size_t, size_t, int32_t>>& connections) const {
        
        // this is an easy way to ensure that all adjacency lists are ordered by index
        auto rev_adj = reverse_adjacencies(adj);
        auto fwd_adj = reverse_adjacencies(rev_adj);
        
        map<pair<vector<size_t>, vector<size_t>>, vector<size_t>> neighbor_groups;
        for (size_t i = 0; i < adj.size(); ++i) {
            neighbor_groups[make_pair(rev_adj[i], fwd_adj[i])].push_back(i);
        }
        
#ifdef debug_spliced_surject
        cerr << "neighbor groups:" << endl;
        for (const auto& group : neighbor_groups) {
            cerr << "(";
            for (size_t i = 0; i < group.first.first.size(); ++i) {
                if (i != 0){
                    cerr << ", ";
                }
                cerr << group.first.first[i];
            }
            cerr << ") (";
            for (size_t i = 0; i < group.first.second.size(); ++i) {
                if (i != 0){
                    cerr << ", ";
                }
                cerr << group.first.second[i];
            }
            cerr << ")" << endl;
            for (auto i : group.second) {
                cerr << "\t" << i << endl;
            }
        }
#endif
        
        vector<size_t> to_remove;
        for (const auto& group : neighbor_groups) {
            // only remove dominated chunks if they have the same, non-empty set of neighbors
            if (group.second.size() > 1 && (!group.first.first.empty() || !group.first.second.empty())) {
                vector<int64_t> total_lengths(group.second.size());
                int64_t max_total_length = 0;
                for (size_t i = 0; i < group.second.size(); ++i) {
                    auto& chunk = path_chunks[group.second[i]];
                    total_lengths[i] = path_from_length(chunk.second) + (chunk.first.second - chunk.first.first);
                    // don't count softclips
                    if (chunk.first.first == src_sequence.begin()) {
                        const auto& first_edit = *chunk.second.mapping().begin()->edit().begin();
                        if (first_edit.from_length() == 0) {
                            total_lengths[i] -= first_edit.to_length();
                        }
                    }
                    if (chunk.first.second == src_sequence.end()) {
                        const auto& last_edit = *chunk.second.mapping().rbegin()->edit().rbegin();
                        if (last_edit.from_length() == 0) {
                            total_lengths[i] -= last_edit.to_length();
                        }
                    }
                    max_total_length = max(total_lengths[i], max_total_length);
                }
                for (size_t i = 0; i < group.second.size(); ++i) {
                    if (total_lengths[i] < max_total_length - 2 * dominated_path_chunk_diff) {
                        to_remove.push_back(group.second[i]);
                    }
                }
            }
        }
        
        if (!to_remove.empty()) {
#ifdef debug_spliced_surject
            cerr << "marked for removal (unless has a connection):" << endl;
            for (auto i : to_remove) {
                cerr << "\t" << i << endl;
            }
#endif
            
            unordered_set<size_t> connected;
            for (const auto& connection : connections) {
                connected.insert(get<0>(connection));
                connected.insert(get<1>(connection));
            }
            
            vector<bool> do_remove(fwd_adj.size(), false);
            for (size_t i : to_remove) {
                if (!connected.count(i)) {
                    do_remove[i] = true;
                }
            }
            
            vector<size_t> removed_before(fwd_adj.size() + 1, 0);
            for (size_t i = 0; i < fwd_adj.size(); ++i) {
                if (do_remove[i]) {
                    removed_before[i + 1] = removed_before[i] + 1;
                }
                else {
                    if (removed_before[i]) {
                        fwd_adj[i - removed_before[i]] = std::move(fwd_adj[i]);
                        path_chunks[i - removed_before[i]] = std::move(path_chunks[i]);
                        ref_chunks[i - removed_before[i]] = std::move(ref_chunks[i]);
                    }
                    removed_before[i + 1] = removed_before[i];
                }
            }
            fwd_adj.resize(fwd_adj.size() - removed_before.back());
            path_chunks.resize(fwd_adj.size());
            ref_chunks.resize(fwd_adj.size());
            
            for (auto& adj_list : fwd_adj) {
                size_t removed_so_far = 0;
                for (size_t i = 0; i < adj_list.size(); ++i) {
                    if (do_remove[adj_list[i]]) {
                        ++removed_so_far;
                    }
                    else {
                        adj_list[i - removed_so_far] = adj_list[i] - removed_before[adj_list[i]];
                    }
                }
                adj_list.resize(adj_list.size() - removed_so_far);
            }
            
            for (auto& connection : connections) {
                get<0>(connection) -= removed_before[get<0>(connection)];
                get<1>(connection) -= removed_before[get<1>(connection)];
            }
        }
        return fwd_adj;
    }

    void Surjector::prune_unconnectable(vector<vector<size_t>>& adj,
                                        vector<vector<tuple<size_t, int32_t, bool>>>& splice_adj,
                                        vector<size_t>& component,
                                        vector<vector<size_t>>& comp_groups,
                                        vector<path_chunk_t>& path_chunks,
                                        vector<pair<step_handle_t, step_handle_t>>& ref_chunks) const {
        
        // record which path chunks and component groups have connection adjacencies
        vector<bool> has_connection_from(adj.size(), false), has_connection_to(adj.size(), false);
        vector<bool> comp_has_connection_from(comp_groups.size(), false), comp_has_connection_to(comp_groups.size(), false);
        for (size_t i = 0; i < splice_adj.size(); ++i) {
            for (auto& edge : splice_adj[i]) {
                if (get<2>(edge)) {
                    has_connection_from[i] = true;
                    comp_has_connection_from[component[i]] = true;
                    has_connection_to[get<0>(edge)] = true;
                    comp_has_connection_to[component[get<0>(edge)]] = true;
                }
            }
        }
        
        // record which path chunks are reachable from the connections adjacencies
        vector<bool> connects_forward(adj.size(), false), connects_backward(adj.size(), false);
        for (size_t i = 0; i < adj.size(); ++i) {
            size_t j = adj.size() - i - 1;
            connects_forward[i] = connects_forward[i]  || has_connection_to[i];
            connects_backward[j] = connects_backward[j] || has_connection_from[j];
            for (auto k : adj[i]) {
                connects_forward[k] = connects_forward[k] || connects_forward[i];
            }
            for (auto k : adj[j]) {
                connects_backward[j] = connects_backward[j] || connects_backward[k];
            }
        }
        
#ifdef debug_prune_unconnectable
        cerr << "connects forward:" << endl;
        for (size_t i = 0; i < adj.size(); ++i) {
            cerr << "\t" << i << ": " << connects_forward[i] << endl;
        }
        cerr << "connects backward:" << endl;
        for (size_t i = 0; i < adj.size(); ++i) {
            cerr << "\t" << i << ": " << connects_backward[i] << endl;
        }
#endif
        
        // mark path chunks for removal if a component has a connection but the
        // chunks don't occur on any interconnectino paths
        vector<unordered_set<size_t>> to_remove_by_group(comp_groups.size());
        for (size_t i = 0; i < adj.size(); ++i) {
            size_t grp = component[i];
            if ((comp_has_connection_to[grp] && !connects_forward[i])
                || (comp_has_connection_from[grp] && !connects_backward[i])) {
                to_remove_by_group[grp].insert(i);
#ifdef debug_prune_unconnectable
                cerr << "marking " << i << " for removal" << endl;
#endif
            }
        }
        
        // filter out the chunks
        vector<size_t> removed(adj.size() + 1, 0);
        for (size_t i = 0; i < adj.size(); ++i) {
            size_t grp = component[i];
            // remove if not on an inter-connection path, but don't remove an entire group
            // TODO: but how can we be sure to produce sensible results when an entire group
            // should be removed?
            if (to_remove_by_group[grp].count(i)
                && to_remove_by_group[grp].size() < comp_groups[grp].size()) {
#ifdef debug_prune_unconnectable
                cerr << "removing " << i << endl;
#endif
                removed[i + 1] = removed[i] + 1;
            }
            else {
                size_t removed_so_far = removed[i];
                removed[i + 1] = removed_so_far;
                if (removed_so_far) {
                    adj[i - removed_so_far] = std::move(adj[i]);
                    splice_adj[i - removed_so_far] = std::move(splice_adj[i]);
                    path_chunks[i - removed_so_far] = std::move(path_chunks[i]);
                    ref_chunks[i - removed_so_far] = std::move(ref_chunks[i]);
                    component[i - removed_so_far] = component[i];
                }
            }
        }
        
        if (removed.back()) {
            adj.resize(adj.size() - removed.back());
            splice_adj.resize(adj.size());
            path_chunks.resize(adj.size());
            ref_chunks.resize(adj.size());
            component.resize(adj.size());
            
            // rewire the adjacencies to the correct chunks
            for (auto& adj_list : adj) {
                size_t adj_removed = 0;
                for (size_t i = 0; i < adj_list.size(); ++i) {
                    if (removed[adj_list[i]] != removed[adj_list[i] + 1]) {
                        ++adj_removed;
                    }
                    else {
                        adj_list[i - adj_removed] = adj_list[i] - removed[adj_list[i]];
                    }
                }
                adj_list.resize(adj_list.size() - adj_removed);
            }
            
#ifdef debug_prune_unconnectable
            cerr << "rewired adj list:" << endl;
            for (size_t i = 0; i < adj.size(); ++i) {
                cerr << i << ":";
                for (auto j : adj[i]) {
                    cerr << " " << j;
                }
                cerr << endl;
            }
#endif
            
            // rewire the splice adjacencies to the correct chunks
            for (auto& splice_adj_list : splice_adj) {
                size_t adj_removed = 0;
                for (size_t i = 0; i < splice_adj_list.size(); ++i) {
                    auto& edge = splice_adj_list[i];
                    if (removed[get<0>(edge)] != removed[get<0>(edge) + 1]) {
                        ++adj_removed;
                    }
                    else {
                        splice_adj_list[i - adj_removed] = make_tuple(get<0>(edge) - removed[get<0>(edge)], get<1>(edge), get<2>(edge));
                    }
                }
                splice_adj_list.resize(splice_adj_list.size() - adj_removed);
            }
            
#ifdef debug_prune_unconnectable
            cerr << "rewired splice adj list:" << endl;
            for (size_t i = 0; i < splice_adj.size(); ++i) {
                cerr << i << ":";
                for (auto edge : splice_adj[i]) {
                    cerr << " (" << get<0>(edge) << " " << get<1>(edge) << " " << get<2>(edge) << ")";
                }
                cerr << endl;
            }
#endif
            
            // correct the indexes in the group
            for (auto& group : comp_groups) {
                size_t grp_removed = 0;
                for (size_t i = 0; i < group.size(); ++i) {
                    if (removed[group[i]] != removed[group[i] + 1]) {
                        ++grp_removed;
                    }
                    else {
                        group[i - grp_removed] = group[i] - removed[group[i]];
                    }
                }
                group.resize(group.size() - grp_removed);
            }
            
        }
    }

    vector<pair<vector<size_t>, vector<size_t>>> Surjector::find_constriction_bicliques(const vector<vector<size_t>>& adj,
                                                                                        const string& src_sequence,
                                                                                        const string& src_quality,
                                                                                        vector<path_chunk_t>& path_chunks,
                                                                                        vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                                                                        const vector<tuple<size_t, size_t, int32_t>>& connections) const {
        
        auto connected_by_edge = [&](size_t i, size_t j) {
            const auto& final_mapping = *path_chunks[i].second.mapping().rbegin();
            const auto& final_position = final_mapping.position();
            const auto& initial_position = path_chunks[j].second.mapping().begin()->position();
            handle_t handle = graph->get_handle(final_position.node_id(),
                                                final_position.is_reverse());
            if (initial_position.offset() == 0
                && final_position.offset() + mapping_from_length(final_mapping) == graph->get_length(handle)
                && graph->has_edge(handle, graph->get_handle(initial_position.node_id(), initial_position.is_reverse()))) {
                return true;
            }
            else {
                return false;
            }
        };
        
        // are we on the reverse or forward strand of the path
        const bool path_rev = (graph->get_is_reverse(graph->get_handle_of_step(ref_chunks[0].first))
                               != path_chunks[0].second.mapping(0).position().is_reverse());

        auto rev_adj = reverse_adjacencies(adj);
        
        size_t num_comps = 0;
        auto comps = connected_components(adj, rev_adj, &num_comps);
        
        vector<size_t> fwd(adj.size(), 0), bwd(adj.size(), 0);
        vector<size_t> total_comp_paths(num_comps, 0);
        
        for (int64_t i = adj.size() - 1; i >= 0; --i) {
            if (adj[i].empty()) {
                // sink node
                bwd[i] = 1;
            }
            else {
                for (size_t j : adj[i]) {
                    bwd[i] += bwd[j];
                }
            }
            if (rev_adj[i].empty()) {
                // source node, add paths to total
                total_comp_paths[comps[i]] += bwd[i];
            }
        }
        
        
        for (int64_t i = 0; i < adj.size(); ++i) {
            if (rev_adj[i].empty()) {
                // source node
                fwd[i] = 1;
            }
            else {
                for (size_t j : rev_adj[i]) {
                    fwd[i] += fwd[j];
                }
            }
        }
        
#ifdef debug_constrictions
        cerr << "forward counts" << endl;
        for (size_t i = 0; i < fwd.size(); ++i) {
            cerr << "\t" << i << ": " << fwd[i] << endl;
        }
        cerr << "backward counts" << endl;
        for (size_t i = 0; i < bwd.size(); ++i) {
            cerr << "\t" << i << ": " << bwd[i] << endl;
        }
#endif
        
        unordered_set<pair<size_t, bool>> enqueued;
        vector<vector<pair<size_t, bool>>> adjacency_components;
        for (size_t i = 0; i < adj.size(); ++i) {
            for (bool left : {true, false}) {
                if (!enqueued.count(make_pair(i, left))) {
                    
                    // start new adjacency component
                    adjacency_components.emplace_back();
                    auto& adj_component = adjacency_components.back();
                    
                    // init queue
                    vector<pair<size_t, bool>> queue;
                    queue.emplace_back(i, left);
                    enqueued.emplace(i, left);
                    
                    // DFS bouncing back and forth across the sides
                    while (!queue.empty()) {
                        auto side = queue.back();
                        queue.pop_back();
                        adj_component.emplace_back(side);
                        
                        const auto& edges = side.second ? rev_adj[side.first] : adj[side.first];
                        for (size_t j : edges) {
                            if (!enqueued.count(make_pair(j, !side.second))) {
                                enqueued.emplace(j, !side.second);
                                queue.emplace_back(j, !side.second);
                            }
                        }
                    }
                    
                }
            }
        }
        
#ifdef debug_constrictions
        cerr << "adjacency components" << endl;
        for (size_t i = 0; i < adjacency_components.size(); ++i) {
            cerr << "component " << i << ":" << endl;
            for (auto side : adjacency_components[i]) {
                cerr << "\t" << side.first << " " << "RL"[side.second] << endl;
            }
        }
#endif
        
        // reorganize the connections into an adjacency list
        unordered_map<size_t, unordered_set<size_t>> connection_adj;
        for (const auto& connection : connections) {
            connection_adj[get<0>(connection)].emplace(get<1>(connection));
        }
        
        // init return value
        vector<pair<vector<size_t>, vector<size_t>>> return_val;
        
        for (auto& adj_component : adjacency_components) {
            if (adj_component.size() == 1) {
                // trivial component (probably at start or end)
                continue;
            }
            
#ifdef debug_constrictions
            cerr << "checking adjacency component containing" << endl;
            for (auto side : adj_component) {
                cerr << "\t" << side.first << " " << "RL"[side.second] << endl;
            }
#endif
            
            // record if there are any deletions
            vector<size_t> deletion_chunks;
            for (auto chunk_side : adj_component) {
                if (path_chunks[chunk_side.first].first.first == path_chunks[chunk_side.first].first.second) {
                    deletion_chunks.push_back(chunk_side.first);
#ifdef debug_constrictions
                    cerr << "chunk " << chunk_side.first << " is a deletion" << endl;
#endif
                }
            }
            
            // iterate over choices of left/right side for deletion chunks
            for (size_t iter = 0, end = (1 << min<size_t>(deletion_chunks.size(), 16)); iter < end; ++iter) {
                          
#ifdef debug_constrictions
                cerr << "checking left-right combination " << iter << " of " << end << endl;
#endif
                
                // we will fill out the left and right side of this potential splice biclique
                unordered_set<size_t> left_side, right_side;
                
                size_t deletion_chunk_idx = 0;
                for (auto chunk_side : adj_component) {
                    if (deletion_chunk_idx < deletion_chunks.size() && chunk_side.first == deletion_chunks[deletion_chunk_idx]) {
                        // deletions can go on either side,
                        if (iter & (1 << deletion_chunk_idx)) {
#ifdef debug_constrictions
                            cerr << "deletion chunk " << chunk_side.first << " goes to left side" << endl;
#endif
                            left_side.insert(chunk_side.first);
                        }
                        else {
#ifdef debug_constrictions
                            cerr << "deletion chunk " << chunk_side.first << " goes to right side" << endl;
#endif
                            right_side.insert(chunk_side.first);
                        }
                        ++deletion_chunk_idx;
                    }
                    else if (chunk_side.second) {
                        right_side.insert(chunk_side.first);
                    }
                    else {
                        left_side.insert(chunk_side.first);
                    }
                }
                
                // record which pairs have a connection
                bool incompatible = false;
                unordered_set<size_t> left_connected, right_connected;
                for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                    auto adj_it = connection_adj.find(*left_it);
                    if (adj_it != connection_adj.end()) {
                        for (auto right_it = adj_it->second.begin(); right_it != adj_it->second.end() && !incompatible; ++right_it) {
                            
#ifdef debug_constrictions
                            cerr << "looking at connection between " << *left_it << " and " << *right_it << endl;
#endif
                            if (right_side.count(*right_it)) {
                                left_connected.insert(*left_it);
                                right_connected.insert(*right_it);
                            }
                            else {
                                // the direction of this connection are not consistent with the left and right
                                // side of this iteration
#ifdef debug_constrictions
                                cerr << "connection is incompatible" << endl;
#endif
                                incompatible = true;
                                break;
                            }
                        }
                    }
                }
                
                if (incompatible) {
                    // the division of deletions to the left and right side is not compatible with the
                    // connections
                    continue;
                }
                
                // do the non-connected edges form a biclique?
                for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                    if (left_connected.count(*left_it)) {
                        continue;
                    }
                    size_t num_clique_edges = 0;
                    for (auto i : adj[*left_it]) {
                        if (right_connected.count(i)) {
                            // we don't worry about it if the node has a connection, because it will lose
                            // all of its edges anyway
                            continue;
                        }
                        if (right_side.count(i)) {
                            // this looks like it could be a splice junction
                            ++num_clique_edges;
                        }
                        else {
#ifdef debug_constrictions
                            cerr << "adjacency " << *left_it << " -> " << i << " is " << (right_side.count(i) ? "not connected by a graph edge" : "missing") << endl;
#endif
                            incompatible = true;
                            break;
                        }
                    }
#ifdef debug_constrictions
                    cerr << "found " << num_clique_edges << " out of expected " << (right_side.size() - right_connected.size()) << " on " << *left_it << "L" << endl;
#endif
                    incompatible = incompatible || (num_clique_edges != right_side.size() - right_connected.size());
                }
                
                if (incompatible) {
                    // we have edges going to outside the biclique, or we have edges missing
                    // from the biclique
#ifdef debug_constrictions
                    cerr << "this left-right combination (" << iter << " of " << end << ") is incompatible" << endl;
#endif
                    continue;
                }
                
                // count up the walks through this biclique
                size_t walk_total = 0;
                for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                    for (auto j : adj[*left_it]) {
                        walk_total += fwd[*left_it] * bwd[j];
                    }
                }
                
#ifdef debug_constrictions
                cerr << "biclique has a walk total of " << walk_total << " compared to component total " << total_comp_paths[comps[adj_component.front().first]] << endl;
#endif
                
                if (walk_total != total_comp_paths[comps[adj_component.front().first]]) {
                    // not a constriction
                    continue;
                }
                
                for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                    if (left_connected.count(*left_it)) {
                        continue;
                    }
                    size_t num_clique_edges = 0;
                    for (auto i : adj[*left_it]) {
                        if (right_connected.count(i)) {
                            // we don't worry about it if the node has a connection, because it will lose
                            // all of its edges anyway
                            continue;
                        }
#ifdef debug_constrictions
                        const auto& p1 = path_chunks[*left_it].second.mapping(path_chunks[*left_it].second.mapping_size() - 1).position();
                        const auto& p2 = path_chunks[i].second.mapping(0).position();
                        cerr << "read gap between " << *left_it << " and " << i << " is " << (path_chunks[i].first.first - path_chunks[*left_it].first.second) << ", connected by an edge at " << p1.node_id() << " " << p1.is_reverse() << " -> " << p2.node_id() << " " << p2.is_reverse() << "? " << connected_by_edge(*left_it, i) << endl;
#endif
                        if (path_chunks[*left_it].first.second != path_chunks[i].first.first || !connected_by_edge(*left_it, i)) {
#ifdef debug_constrictions
                            cerr << "fail deletion along edge condition in adjacency from " << *left_it << " to " << i << " with read positions " << (path_chunks[*left_it].first.second - src_sequence.begin()) << " and " << (path_chunks[i].first.first - src_sequence.begin()) << ", connected by edge? " << connected_by_edge(*left_it, i) << endl;
#endif
                            incompatible = true;
                            break;
                        }
                    }
                }
                
                if (incompatible) {

#ifdef debug_constrictions
                    cerr << "not all adjacencies in constriction are pure deletions on edges, attempting to repair the splice site"<< endl;
#endif
                    // it's a constriction biclique, but it doesn't have a pure deletion or pure adjacency
                    // we'll try to see if we can recover a splice junction here by
                    incompatible = false;
                    
                    int64_t max_dist = 0;
                    for (auto i : left_side) {
                        if (left_connected.count(i)) {
                            continue;
                        }
                        const auto& final_mapping = *path_chunks[i].second.mapping().rbegin();
                        for (auto j : right_side) {
                            if (right_connected.count(j)) {
                                continue;
                            }
                            const auto& initial_mapping = *path_chunks[j].second.mapping().begin();
                            bool path_rev = (graph->get_is_reverse(graph->get_handle_of_step(ref_chunks[j].first))
                                             != initial_mapping.position().is_reverse());
                            int64_t path_dist = 0;
                            if (path_rev) {
                                path_dist = (graph->get_position_of_step(ref_chunks[i].second)
                                             + graph->get_length(graph->get_handle_of_step(ref_chunks[i].second))
                                             - final_mapping.position().offset()
                                             - mapping_from_length(final_mapping)
                                             - graph->get_position_of_step(ref_chunks[j].first)
                                             - graph->get_length(graph->get_handle_of_step(ref_chunks[j].first))
                                             + initial_mapping.position().offset());
                            }
                            else {
                                path_dist = (graph->get_position_of_step(ref_chunks[j].first)
                                             + initial_mapping.position().offset()
                                             - graph->get_position_of_step(ref_chunks[i].second)
                                             - final_mapping.position().offset()
                                             - mapping_from_length(final_mapping));
                            }
                            max_dist = max(max_dist, path_dist);
                        }
                    }
                    
#ifdef debug_constrictions
                    cerr << "max path distance is " << max_dist << ", compared to minimum for repair " << min_splice_repair_length << endl;
#endif
                    
                    if (max_dist < min_splice_repair_length) {
                        // all of the sides are close together on the path, so it's likely to be just variation
                        // and even if not then it won't be too terrible to just align it
                        continue;
                    }
                    
                    // make alignmments to the connecting graph across all of these edges
                    
                    vector<vector<Alignment>> repair_alns;
                    repair_alns.reserve(left_side.size());
                    
                    int64_t max_aln_length = (get_aligner()->scorer->longest_detectable_gap(src_sequence.size())
                                              + (path_chunks[*right_side.begin()].first.first
                                                 - path_chunks[*left_side.begin()].first.second));
                    for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                        if (left_connected.count(*left_it)) {
                            continue;
                        }
                        repair_alns.emplace_back();
                        repair_alns.back().reserve(right_side.size());
                        auto left_pos = final_position(path_chunks[*left_it].second);
                        for (auto i : right_side) {
                            if (right_connected.count(i)) {
                                // we don't worry about it if the node has a connection, because it will lose
                                // all of its edges anyway
                                continue;
                            }
#ifdef debug_constrictions
                            cerr << "attempting to repair splice adjacency from " << *left_it << " to " << i << " with read interval " << (path_chunks[*left_it].first.second - src_sequence.begin()) << ":" << (path_chunks[i].first.first - src_sequence.begin()) << endl;
#endif
                            
                            auto right_pos = initial_position(path_chunks[i].second);
                            
                            bdsg::HashGraph connecting;
                            auto id_trans = algorithms::extract_connecting_graph(graph, &connecting, max_aln_length,
                                                                                 left_pos, right_pos, true);
                            
                            
#ifdef debug_constrictions
                            cerr << "connecting graph between " << left_pos << " and " << right_pos << ":" << endl;
                            connecting.for_each_handle([&](const handle_t& handle) {
                                cerr << connecting.get_id(handle) << " " << connecting.get_sequence(handle) << endl;
                                connecting.follow_edges(handle, true, [&](const handle_t& prev) {
                                    cerr << "\t" << connecting.get_id(prev) << " <-" << endl;
                                });
                                connecting.follow_edges(handle, false, [&](const handle_t& next) {
                                    cerr << "\t-> " << connecting.get_id(next) << endl;
                                });
                            });
#endif
                            
                            // remove any handles in the connecting graph that aren't on the path
                            path_handle_t path_handle = graph->get_path_handle_of_step(ref_chunks.front().first);
                            vector<handle_t> off_path_handles;
                            connecting.for_each_handle([&](const handle_t& handle) {
                                bool found = false;
                                graph->for_each_step_on_handle(graph->get_handle(connecting.get_id(handle)),
                                                               [&](const step_handle_t& step) {
                                    found = graph->get_path_handle_of_step(step) == path_handle;
                                    return !found;
                                });
                                if (!found) {
                                    off_path_handles.push_back(handle);
                                }
                            });
                            for (handle_t handle : off_path_handles) {
                                connecting.destroy_handle(handle);
                            }
                            
                            // TODO: we could probably dagify, but i don't want to worry about it yet
                            if (connecting.get_node_count() == 0 || !handlealgs::is_directed_acyclic(&connecting)
                                || algorithms::num_components(connecting) != 1) {
#ifdef debug_constrictions
                                cerr << "did not get well-behaved intervening graph: " << connecting.get_node_count() << " nodes, acyclic? " << handlealgs::is_directed_acyclic(&connecting) << ", components " << algorithms::num_components(connecting) << endl;
#endif
                                incompatible = true;
                                break;
                            }
                            
                            // make the graph single stranded
                            auto orientation = handlealgs::single_stranded_orientation(&connecting);
                            if (orientation.empty()) {
#ifdef debug_constrictions
                                cerr << "graph does not have a single stranded orientation" << endl;
#endif
                                incompatible = true;
                                break;
                            }
                            for (auto handle : orientation) {
                                if (id_trans[connecting.get_id(handle)] == id(left_pos)) {
                                    if (connecting.get_is_reverse(handle) != is_rev(left_pos)) {
                                        // the orientation we got doesn't match our bounding positions, flip it
                                        for (auto& handle : orientation) {
                                            handle = connecting.flip(handle);
                                        }
                                    }
                                    break;
                                }
                            }
                            unordered_map<id_t, pair<id_t, bool>> oriented_trans;
                            for (auto& handle : orientation) {
                                oriented_trans[connecting.get_id(handle)] = make_pair(id_trans[connecting.get_id(handle)],
                                                                                      connecting.get_is_reverse(handle));
                                handle = connecting.apply_orientation(handle);
                            }

#ifdef debug_constrictions
                            cerr << "connecting graph after pruning to the path and orienting:" << endl;
                            connecting.for_each_handle([&](const handle_t& handle) {
                                cerr << connecting.get_id(handle) << " " << connecting.get_sequence(handle) << endl;
                                connecting.follow_edges(handle, true, [&](const handle_t& prev) {
                                    cerr << "\t" << connecting.get_id(prev) << " <-" << endl;
                                });
                                connecting.follow_edges(handle, false, [&](const handle_t& next) {
                                    cerr << "\t-> " << connecting.get_id(next) << endl;
                                });
                            });
#endif
                            
                            // make sure everything is still reachable after pruning
                            // TODO: might be cheaper to not do the work for strict max length in extraction since
                            // we duplicate it here, but also this code path is rare, so whatever
                            algorithms::prune_to_connecting_graph(connecting, connecting.get_handle(id(left_pos)),
                                                                  connecting.get_handle(id(right_pos)));
                            
#ifdef debug_constrictions
                            cerr << "connecting graph after pruning for reachability:" << endl;
                            connecting.for_each_handle([&](const handle_t& handle) {
                                cerr << connecting.get_id(handle) << " " << connecting.get_sequence(handle) << endl;
                                connecting.follow_edges(handle, true, [&](const handle_t& prev) {
                                    cerr << "\t" << connecting.get_id(prev) << " <-" << endl;
                                });
                                connecting.follow_edges(handle, false, [&](const handle_t& next) {
                                    cerr << "\t-> " << connecting.get_id(next) << endl;
                                });
                            });
#endif
                                                        
                            repair_alns.back().emplace_back();
                            auto& aln = repair_alns.back().back();
                            aln.set_sequence(string(path_chunks[*left_it].first.second,
                                                    path_chunks[i].first.first));
                            if (!src_quality.empty()) {
                                auto qual_begin = src_quality.begin() + (path_chunks[*left_side.begin()].first.second - src_sequence.begin());
                                aln.set_quality(string(qual_begin, qual_begin + aln.sequence().size()));
                            }
                            
                            // do the alignment
                            // TODO: Use the dp_aligner here, but also still account for quality (we need 2?)
                            // TODO: Account for quality in all the other get_aligner calls!
                            get_aligner(!src_quality.empty())->align_global_banded(aln, connecting, 1, true);
                            
                            auto first_pos = aln.mutable_path()->mutable_mapping(0)->mutable_position();
                            first_pos->set_offset(offset(left_pos));
#ifdef debug_constrictions
                            cerr << "raw connecting alignment" << endl;
                            cerr << pb2json(aln) << endl;
#endif
                                                        
                            if (mapping_from_length(aln.path().mapping(aln.path().mapping_size() - 1)) == 0
                                && mapping_to_length(aln.path().mapping(aln.path().mapping_size() - 1)) == 0) {
                                // the last mapping is to an empty node
                                aln.mutable_path()->mutable_mapping()->DeleteSubrange(aln.path().mapping_size() - 1, 1);
                            }
                            
                            if (aln.path().mapping_size() != 0 && mapping_from_length(aln.path().mapping(0)) == 0
                                && mapping_to_length(aln.path().mapping(0)) == 0) {
                                // the first mapping is to an empty node
                                aln.mutable_path()->mutable_mapping()->DeleteSubrange(0, 1);
                            }
                            
                            translate_oriented_node_ids(*aln.mutable_path(), oriented_trans);
#ifdef debug_constrictions
                            cerr << "processed connecting alignment" << endl;
                            cerr << pb2json(aln) << endl;
#endif
                        }
                    }
                    
                    if (incompatible) {
                        // we couldn't make a short connecting graph for at least one of the edges
                        continue;
                    }
                    
                    // we'll record where along the alignment it gets divided into before/after the splice
                    // records of (mapping index, final fwd step, final rev step, prefix end, suffix start)
                    vector<vector<tuple<size_t, step_handle_t, step_handle_t, string::const_iterator, string::const_iterator>>> divisions(repair_alns.size());
                    
                    // TODO: we might not find the same break point if one of the adjacencies is just direct
                    // across the path
                    
                    size_t left_idx = 0;
                    for (auto left_it = left_side.begin(); left_it != left_side.end() && !incompatible; ++left_it) {
                        if (left_connected.count(*left_it)) {
                            continue;
                        }
                        
                        size_t right_idx = 0;
                        for (auto i : right_side) {
                            if (right_connected.count(i)) {
                                // we don't worry about it if the node has a connection, because it will lose
                                // all of its edges anyway
                                continue;
                            }
#ifdef debug_constrictions
                            cerr << "checking divisibility from " << *left_it << " to " << i << endl;
#endif
                            
                            auto& aln = repair_alns[left_idx][right_idx];
                            
                            step_handle_t fwd_step = ref_chunks[*left_it].second;
                            step_handle_t rev_step = ref_chunks[i].first;
                            bool shared_fwd_node = true;
                            if (aln.path().mapping_size() != 0 && aln.path().mapping(0).position().offset() == 0) {
                                // the start of the alignment is on a new node
                                shared_fwd_node = false;
                                fwd_step = path_rev ? graph->get_previous_step(fwd_step) : graph->get_next_step(fwd_step);
                            }
                            bool shared_rev_node = true;
                            if (aln.path().mapping_size() != 0 && path_chunks[i].second.mapping(0).position().offset() == 0) {
                                // the end of the alignment is on a new node
                                shared_rev_node = false;
                                rev_step = path_rev ? graph->get_next_step(rev_step) : graph->get_previous_step(rev_step);
                            }
                            
                            // walk out the prefix of the alignment along the reference
                            int64_t fwd_to_length = 0;
                            int64_t fwd_idx = 0;
                            while (fwd_idx < aln.path().mapping_size()) {
                                handle_t handle = graph->get_handle_of_step(fwd_step);
                                const auto& pos = aln.path().mapping(fwd_idx).position();
                                if (graph->get_id(handle) != pos.node_id() ||
                                    graph->get_is_reverse(handle) != (path_rev != pos.is_reverse())) {
                                    break;
                                }
                                fwd_to_length += mapping_to_length(aln.path().mapping(fwd_idx));
                                fwd_step = path_rev ? graph->get_previous_step(fwd_step) : graph->get_next_step(fwd_step);
                                ++fwd_idx;
                            }
                            
                            // walk the suffix of the alignment along the reference
                            int64_t rev_to_length = 0;
                            int64_t rev_idx = aln.path().mapping_size() - 1;
                            while (rev_idx >= fwd_idx) {
                                handle_t handle = graph->get_handle_of_step(rev_step);
                                const auto& pos = aln.path().mapping(rev_idx).position();
                                if (graph->get_id(handle) != pos.node_id() ||
                                    graph->get_is_reverse(handle) != (path_rev != pos.is_reverse())) {
                                    break;
                                }
                                rev_to_length += mapping_to_length(aln.path().mapping(rev_idx));
                                rev_step = path_rev ? graph->get_next_step(rev_step) : graph->get_previous_step(rev_step);
                                --rev_idx;
                            }
                            
                            if (fwd_idx <= rev_idx) {
                                // you can't walk out the whole alignment along the path
#ifdef debug_constrictions
                                cerr << "could not walk out alignment along the path" << endl;
#endif
                                incompatible = true;
                                break;
                            }
                            
                            if (fwd_idx != 0 || !shared_fwd_node) {
                                // nudge back the forward step to the last match
                                fwd_step = path_rev ? graph->get_next_step(fwd_step) : graph->get_previous_step(fwd_step);
                            }
                            if (rev_idx != aln.path().mapping_size() - 1 || !shared_rev_node) {
                                // nudge back the reverse step to the last match
                                rev_step = path_rev ? graph->get_previous_step(rev_step) : graph->get_next_step(rev_step);
                            }
#ifdef debug_constrictions
                            cerr << "divided at mapping index " << fwd_idx << ", steps at " << graph->get_position_of_step(fwd_step) << ", " << graph->get_position_of_step(rev_step) << endl;
#endif
                            
                            // record the break in the alignment
                            divisions[left_idx].emplace_back(fwd_idx, fwd_step, rev_step,
                                                             path_chunks[*left_it].first.second + fwd_to_length,
                                                             path_chunks[i].first.first - rev_to_length);
                            
                            ++right_idx;
                        }
                        ++left_idx;
                    }
                    
                    if (incompatible) {
                        continue;
                    }
                    
                    // now check to make sure that all prefixes are identical
                    
                    for (size_t i = 0; i < divisions.size() && !incompatible; ++i) {
                        for (size_t j = 1, n = get<0>(divisions[i].front()); j < divisions.front().size() && !incompatible; ++j) {
                            if (get<3>(divisions[i][j]) != get<3>(divisions[i].front())) {
                                // they don't end at the same read position
#ifdef debug_constrictions
                                cerr << "after alignment, not all left adjacencies are at same read position" << endl;
#endif
                                incompatible = true;
                                break;
                            }
                            if (get<0>(divisions[i][j]) != n) {
                                // they don't have the same number of mappings
                                incompatible = true;
                                break;
                            }
                            // check for equivalence of the mappings
                            for (size_t k = 0; k < n && !incompatible; ++k) {
                                if (!mappings_equivalent(repair_alns[i][j].path().mapping(k),
                                                         repair_alns[i][0].path().mapping(k))) {
                                    incompatible = true;
                                    break;
                                }
                            }
                        }
                    }
                    
                    if (incompatible) {
#ifdef debug_constrictions
                        cerr << "not all alignment prefixes match" << endl;
#endif
                        continue;
                    }
                    
                    // and also check to make sure that all suffixes are identical
                    
                    for (size_t j = 0; j < divisions[0].size() && !incompatible; ++j) {
                        int64_t n = repair_alns[0][j].path().mapping_size() - get<0>(divisions[0][j]);
                        for (size_t i = 1; i < divisions.size() && !incompatible; ++i) {
                            
                            if (get<4>(divisions[i][j]) != get<4>(divisions[0][j])) {
                                // they don't end at the same read position
#ifdef debug_constrictions
                                cerr << "after alignment, not all right adjacencies are at same read position" << endl;
#endif
                                incompatible = true;
                                break;
                            }
                            if (repair_alns[i][j].path().mapping_size() - get<0>(divisions[i][j]) != n) {
                                // they don't have the same number of mappings
                                incompatible = true;
                                break;
                            }
                            for (size_t k = 0; k < n && !incompatible; ++k) {
                                if (!mappings_equivalent(repair_alns[i][j].path().mapping(get<0>(divisions[i][j]) + k),
                                                         repair_alns[0][j].path().mapping(get<0>(divisions[0][j]) + k))) {
                                    // the mappings aren't equivalent
                                    // TODO: a better condition would be equal scoring, same length
                                    incompatible = true;
                                    break;
                                }
                            }
                        }
                    }
                    
                    if (incompatible) {
#ifdef debug_constrictions
                        cerr << "not all alignment suffixes match" << endl;
#endif
                        continue;
                    }

#ifdef debug_constrictions
                    cerr << "splice adjacency is repairable, filling in paths" << endl;
#endif
                    
                    // we've finally guaranteed that we can repair a missed splice edge alignment
                    // and can now update the chunks accordingly
                    
                    size_t left = 0, right = 0;
                    for (auto i : left_side) {
                        if (left_connected.count(i)) {
#ifdef debug_constrictions
                            cerr << "skipping left side " << i << ", which has a connection" << endl;
#endif
                            continue;
                        }
                        size_t n = get<0>(divisions[left][0]);
                        if (n == 0) {
#ifdef debug_constrictions
                            cerr << "left side " << i << " does not need to be extended" << endl;
#endif
                            ++left;
                            continue;
                        }
#ifdef debug_constrictions
                        cerr << "extend left sequence " << i << " from " << string(path_chunks[i].first.first, path_chunks[i].first.second);
#endif
                        
                        path_chunks[i].first.second = get<3>(divisions[left][0]);
                        
#ifdef debug_constrictions
                        cerr << " to " << string(path_chunks[i].first.first, path_chunks[i].first.second) << endl;
                        cerr << "move left step from position " << graph->get_position_of_step(ref_chunks[i].second);
#endif
                        
                        ref_chunks[i].second = get<1>(divisions[left][0]);
#ifdef debug_constrictions
                        cerr << " to " << graph->get_position_of_step(ref_chunks[i].second) << endl;
#endif
                        
                        // check if we need to merge the first and last mappings
                        size_t k = 0;
                        auto final_mapping = path_chunks[i].second.mutable_mapping(path_chunks[i].second.mapping_size() - 1);
                        const auto& final_position = final_mapping->position();
                        const auto& aln = repair_alns[left][0];
                        const auto& first_mapping = aln.path().mapping(0);
                        const auto& first_position = first_mapping.position();
                        if (final_position.node_id() == first_position.node_id() &&
                            final_position.is_reverse() == first_position.is_reverse() &&
                            final_position.offset() + mapping_from_length(*final_mapping) == first_position.offset()) {
                            
                            for (const auto& edit : first_mapping.edit()) {
                                from_proto_edit(edit, *final_mapping->add_edit());
                            }
                            ++k;
                        }
                        // copy over the rest of the mappings
                        for (; k < n; ++k) {
                            auto mapping = path_chunks[i].second.add_mapping();
                            from_proto_mapping(aln.path().mapping(k), *mapping);
                        }
                        
#ifdef debug_constrictions
                        cerr << "extended left path " << i << " to " << debug_string(path_chunks[i].second) << endl;
#endif
                        ++left;
                    }
                    for (auto i : right_side) {
                        if (right_connected.count(i)) {
#ifdef debug_constrictions
                            cerr << "skipping right side " << i << ", which has a connection" << endl;
#endif
                            continue;
                        }
                        size_t n = get<0>(divisions[0][right]);
                        const auto& aln = repair_alns[0][right];
                        if (n == aln.path().mapping_size()) {
#ifdef debug_constrictions
                            cerr << "right side " << i << " does not need to be extended" << endl;
#endif
                            ++right;
                            continue;
                        }
#ifdef debug_constrictions
                        cerr << "extend right sequence " << i << " from " << string(path_chunks[i].first.first, path_chunks[i].first.second);
#endif
                        
                        path_chunks[i].first.first = get<4>(divisions[0][right]);
                        
#ifdef debug_constrictions
                        cerr << " to " << string(path_chunks[i].first.first, path_chunks[i].first.second) << endl;
                        cerr << "move right step from position " << graph->get_position_of_step(ref_chunks[i].first);
#endif
                        ref_chunks[i].first = get<2>(divisions[0][right]);
#ifdef debug_constrictions
                        cerr << " to " << graph->get_position_of_step(ref_chunks[i].first) << endl;
#endif
                        
                        // copy the repair alignment
                        path_t concat_path;
                        for (size_t k = n; k < aln.path().mapping_size(); ++k) {
                            auto mapping = concat_path.add_mapping();
                            from_proto_mapping(aln.path().mapping(k), *mapping);
                        }
                        
                        // check if we need to merge the first and last mappings
                        auto final_mapping = concat_path.mutable_mapping(concat_path.mapping_size() - 1);
                        const auto& final_position = final_mapping->position();
                        const auto& first_mapping = path_chunks[i].second.mapping(0);
                        const auto& first_position = first_mapping.position();
                        size_t k = 0;
                        if (final_position.node_id() == first_position.node_id() &&
                            final_position.is_reverse() == first_position.is_reverse() &&
                            final_position.offset() + mapping_from_length(*final_mapping) == first_position.offset()) {
                            for (const auto& edit : first_mapping.edit()) {
                                *final_mapping->add_edit() = edit;
                            }
                            ++k;
                        }
                        
                        // copy over the rest of the original path chunk
                        for (; k < path_chunks[i].second.mapping_size(); ++k) {
                            auto mapping = concat_path.add_mapping();
                            *mapping = path_chunks[i].second.mapping(k);
                        }
                        
                        // replace the original path
                        path_chunks[i].second = std::move(concat_path);
                        
#ifdef debug_constrictions
                        cerr << "extended right path " << i << " to " << debug_string(path_chunks[i].second) << endl;
#endif
                        ++right;
                    }
                }
                
                // we found a pure deletion constriction biclique
#ifdef debug_constrictions
                cerr << "recording a constriction biclique" << endl;
#endif
                
                return_val.emplace_back(vector<size_t>(left_side.begin(), left_side.end()),
                                        vector<size_t>(right_side.begin(), right_side.end()));
                
                auto& biclique = return_val.back();
                sort(biclique.first.begin(), biclique.first.end());
                sort(biclique.second.begin(), biclique.second.end());

            }
        }
        
        return return_val;
    }

    void Surjector::cut_anchors(bool rev_strand, vector<path_chunk_t>& path_chunks,
                                vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                vector<tuple<size_t, size_t, int32_t>>& connections) const {
        
        // TODO: this is very repetitive with the similar function in the main spliced surject
        
        // distance along the path from end of chunk 1 to some mapping on chunk 2
        auto path_distance = [&](size_t chunk_idx_1,
                                 size_t chunk_idx_2, size_t mapping_idx_2) {
            
            step_handle_t step_1 = ref_chunks[chunk_idx_1].second;
            // move right from the beginning of the second chunk if necessary
            step_handle_t step_2 = ref_chunks[chunk_idx_2].first;
            for (size_t i = 0; i < mapping_idx_2; ++i) {
                step_2 = rev_strand ? graph->get_previous_step(step_2) : graph->get_next_step(step_2);
            }
            
            // get the distance component that is on the two mappings
            const auto& mapping_1 = *path_chunks[chunk_idx_1].second.mapping().rbegin();
            const auto& mapping_2 = path_chunks[chunk_idx_2].second.mapping(mapping_idx_2);
            int64_t dist = mapping_2.position().offset() - mapping_1.position().offset() - mapping_from_length(mapping_1);
            
            // get the distance component that is along the path
            if (rev_strand) {
                dist += (graph->get_position_of_step(step_1)
                         + graph->get_length(graph->get_handle_of_step(step_1))
                         - graph->get_position_of_step(step_2)
                         - graph->get_length(graph->get_handle_of_step(step_2)));
            }
            else {
                dist += (graph->get_position_of_step(step_2)
                         - graph->get_position_of_step(step_1));
            }
            return dist;
        };
        
        // put the input in lexicographic order by read interval
        vector<size_t> order = range_vector(path_chunks.size());
        stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
            const auto& interval_1 = path_chunks[i].first;
            const auto& interval_2 = path_chunks[j].first;
            return (interval_1.first < interval_2.first ||
                    (interval_1.first == interval_2.first && interval_1.second < interval_2.second));
        });
        vector<size_t> index(order.size());
        for (size_t i = 0; i < order.size(); i++) {
            index[order[i]] = i;
        }
        // update the connection indexes
        for (auto& connection : connections) {
            get<0>(connection) = index[get<0>(connection)];
            get<1>(connection) = index[get<1>(connection)];
        }

        // swap the order
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            while (index[i] != i) {
#ifdef debug_spliced_surject
                cerr << "reordering chunks, swapping " << i << " and " << index[i] << endl;
#endif
                std::swap(path_chunks[index[i]], path_chunks[i]);
                std::swap(ref_chunks[index[i]], ref_chunks[i]);
                std::swap(index[index[i]], index[i]);
            }
        }
        
        // find any overlaps we want to break
        vector<pair<size_t, size_t>> overlaps;
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            auto i_end = path_chunks[i].first.second;
            for (size_t j = i + 1; j < path_chunks.size() && path_chunks[j].first.first < i_end; ++j) {
                if (i_end < path_chunks[j].first.second) {
                    // the first chunk overlaps the second (note: this check depends on sorting order)
                    
                    // figure out how far we have to go down the second chunk to get past the overlap
                    int64_t to_walk = i_end - path_chunks[j].first.first;
                    int64_t walked = 0;
                    size_t k = 0;
                    for (; k < path_chunks[j].second.mapping_size() && walked < to_walk; ++k) {
                        walked += mapping_to_length(path_chunks[j].second.mapping(k));
                    }
                    if (k < path_chunks[j].second.mapping_size() && path_distance(i, j, k) >= 0) {
                        // we didn't walk off the end of the of second chunk and they're colinear along the path
                        // so we record an overlap
                        overlaps.emplace_back(j, k);
#ifdef debug_spliced_surject
                        cerr << "path chunk " << i << " overlaps " << j << " by " << to_walk << " on read, marking an overlap to split before mapping " << k << " at " << debug_string(path_chunks[j].second.mapping(k)) << endl;
#endif
                    }
                }
            }
        }
        
        if (!overlaps.empty()) {
            
            sort(overlaps.begin(), overlaps.end());
            overlaps.resize(unique(overlaps.begin(), overlaps.end()) - overlaps.begin());
            
#ifdef debug_spliced_surject
            cerr << "performing overlap splits: " << endl;
            for (auto overlap : overlaps) {
                cerr << "\t" << overlap.first << ", " << overlap.second << endl;
            }
#endif
            
            vector<path_chunk_t> split_path_chunks;
            split_path_chunks.reserve(path_chunks.size() + overlaps.size());
            vector<pair<step_handle_t, step_handle_t>> split_ref_chunks;
            split_ref_chunks.reserve(ref_chunks.size() + overlaps.size());
            
            vector<size_t> added_before(path_chunks.size(), 0);
            for (size_t i = 0, j = 0; i < path_chunks.size(); ++i) {
                if (i > 0) {
                    added_before[i] = added_before[i - 1];
                }
                
                if (j < overlaps.size() && overlaps[j].first == i) {
                    // find out how many overlap splits we need to perform
                    size_t n = 1;
                    while (j + n < overlaps.size() && overlaps[j + n].first == i) {
                        ++n;
                    }
#ifdef debug_spliced_surject
                    cerr << "path chunk " << i << " has " << n << " overlap splits" << endl;
#endif
                    // we'll walk along the ref path and the read intervals as we go
                    step_handle_t step = ref_chunks[i].first;
                    auto read_begin = path_chunks[i].first.first;
                    
                    for (size_t k = 0; k <= n; ++k) {
                        // figure out the bounds of mappings we'll move over
                        size_t begin_idx = (k == 0 ? 0 : overlaps[j + k - 1].second);
                        size_t end_idx = (k == n ? path_chunks[i].second.mapping_size() : overlaps[j + k].second);
                        
                        // add the mappings
                        split_path_chunks.emplace_back();
                        auto& path_chunk = split_path_chunks.back();
                        for (size_t l = begin_idx; l < end_idx; ++l) {
                            auto mapping = path_chunk.second.add_mapping();
                            *mapping = path_chunks[i].second.mapping(l);
                        }
                        // identify the read interval
                        path_chunk.first.first = read_begin;
                        path_chunk.first.second = path_chunk.first.first + path_to_length(path_chunk.second);
                        read_begin = path_chunk.first.second;
                        
                        // walk the reference path steps
                        split_ref_chunks.emplace_back();
                        auto& ref_chunk = split_ref_chunks.back();
                        ref_chunk.first = step;
                        for (size_t l = begin_idx + 1; l < end_idx; ++l) {
                            step = rev_strand ? graph->get_previous_step(step) : graph->get_next_step(step);
                        }
                        ref_chunk.second = step;
                        // set up the step for the next iteration
                        step = rev_strand ? graph->get_previous_step(step) : graph->get_next_step(step);
#ifdef debug_spliced_surject
                        cerr << "next split for chunk " << i << " as " << split_path_chunks.size() - 1 << ", consisting of " << endl;
                        cerr << "\t" << string(path_chunk.first.first, path_chunk.first.second) << endl;
                        cerr << "\t" << debug_string(path_chunk.second) << endl;
                        cerr << "\t" << graph->get_position_of_step(ref_chunk.first) << " : " << graph->get_position_of_step(ref_chunk.second) << endl;
#endif
                    }
                    j += n;
                    added_before[i] += n;
                }
                else {
#ifdef debug_spliced_surject
                    cerr << "no splits on chunk " << i << ", add as " << split_path_chunks.size() << endl;
                    cerr << "\t" << string(path_chunks[i].first.first, path_chunks[i].first.second) << endl;
                    cerr << "\t" << debug_string(path_chunks[i].second) << endl;
                    cerr << "\t" << graph->get_position_of_step(ref_chunks[i].first) << " : " << graph->get_position_of_step(ref_chunks[i].second) << endl;
#endif
                    split_path_chunks.emplace_back(std::move(path_chunks[i]));
                    split_ref_chunks.emplace_back(std::move(ref_chunks[i]));
                    
                }
            }
            
            // replace the original path chunks and ref chunks with the split ones
            path_chunks = std::move(split_path_chunks);
            ref_chunks = std::move(split_ref_chunks);
            
            // and update the indexes of the connections
            for (auto& connection : connections) {
                // edges out should be updated for the splits added in that iteration because
                // the come out of the last split segment
                get<0>(connection) += added_before[get<0>(connection)];
                // edges in should only be updated for the splits that happened in earlier
                // iterations (also, these should never be in index 0, would violate
                // colinearity)
                get<1>(connection) += added_before[get<1>(connection) - 1];
            }
        }
    }

    void Surjector::downsample_chunks(const string& src_sequence,
                                      vector<path_chunk_t>& path_chunks,
                                      vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                      vector<tuple<size_t, size_t, int32_t>>& connections) const {
        int64_t total_cov = 0;
        for (const auto& chunk : path_chunks) {
            total_cov += chunk.first.second - chunk.first.first;
        }
        
        if (total_cov < min_fold_coverage_for_downsample * src_sequence.size()) {
#ifdef debug_spliced_surject
            cerr << "average chunk coverage of " << double(total_cov) / src_sequence.size() << " is lower than downsample limit " << min_fold_coverage_for_downsample << endl;
#endif
            return;
        }
        
#ifdef debug_spliced_surject
        cerr << "attempt to downsample chunks to reduce coverage to " << downsample_coverage << endl;
#endif
        
        // there might be a cleverer sweep line algorithm for this, but we'd still need
        // something like a dynamic range max query for the removal stage...
        vector<int> coverage(src_sequence.size(), 0);
        for (auto& chunk : path_chunks) {
            for (int64_t i = chunk.first.first - src_sequence.begin(), n = chunk.first.second - src_sequence.begin(); i < n; ++i) {
                ++coverage[i];
            }
        }
        unordered_set<size_t> connected;
        for (const auto& connection : connections) {
            connected.insert(get<0>(connection));
            connected.insert(get<1>(connection));
        }
        
        // sort so that we remove short anchors first
        auto index = range_vector(path_chunks.size());
        stable_sort(index.begin(), index.end(),
                    [&](size_t i, size_t j) {
            const auto& range1 = path_chunks[i].first;
            const auto& range2 = path_chunks[j].first;
            return range1.second - range1.first < range2.second - range2.first;
        });
        
        unordered_set<size_t> to_remove;
        for (auto i : index) {
            auto& range = path_chunks[i].first;
            if (connected.count(i) || range.second == range.first) {
                // we want to preserve connections, and pure deletions are sometimes important
                // for anchoring
                continue;
            }
            int min_cov = std::numeric_limits<int>::max();
            for (int64_t j = range.first - src_sequence.begin(), n = range.second - src_sequence.begin(); j < n; ++j) {
                min_cov = min(min_cov, coverage[j]);
            }
            if (min_cov > downsample_coverage) {
                // we can remove this one without blowing our target coverage
                to_remove.insert(i);
                for (int64_t j = range.first - src_sequence.begin(), n = range.second - src_sequence.begin(); j < n; ++j) {
                    --coverage[j];
                }
            }
        }
        if (!to_remove.empty()) {
#ifdef debug_spliced_surject
            cerr << "removing " << to_remove.size() << " chunks" << endl;
#endif
            
            vector<size_t> removed_so_far(path_chunks.size() + 1, 0);
            for (size_t i = 0; i < path_chunks.size(); ++i) {
                if (to_remove.count(i)) {
#ifdef debug_spliced_surject
                    cerr << "removing chunk " << i << ": " << string(path_chunks[i].first.first, path_chunks[i].first.second) << endl;
#endif
                    removed_so_far[i + 1] = removed_so_far[i] + 1;
                }
                else {
                    if (removed_so_far[i]) {
                        path_chunks[i - removed_so_far[i]] = std::move(path_chunks[i]);
                        ref_chunks[i - removed_so_far[i]] = std::move(ref_chunks[i]);
                    }
                    removed_so_far[i + 1] = removed_so_far[i];
                }
            }
            path_chunks.resize(path_chunks.size() - to_remove.size());
            ref_chunks.resize(ref_chunks.size() - to_remove.size());
            
            for (auto& connection : connections) {
                get<0>(connection) -= removed_so_far[get<0>(connection)];
                get<1>(connection) -= removed_so_far[get<1>(connection)];
            }
        }
    }

    vector<pair<multipath_alignment_t, pair<step_handle_t, step_handle_t>>>
    Surjector::spliced_surject(const PathPositionHandleGraph* path_position_graph,
                               const string& src_sequence, const string& src_quality,
                               const int32_t src_mapping_quality,
                               const path_handle_t& path_handle, bool rev_strand,
                               vector<path_chunk_t>& path_chunks,
                               vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                               vector<tuple<size_t, size_t, int32_t>>& connections,
                               bool allow_negative_scores, bool deletions_as_splices) const {
                
#ifdef debug_spliced_surject
        cerr << "doing spliced/multipath surject on path " << graph->get_path_name(path_handle) << endl;
#endif
        
        assert(path_chunks.size() == ref_chunks.size());
        
        function<int64_t(size_t,size_t)> path_distance = [&](size_t i, size_t j) {
            const auto& final_mapping = *path_chunks[i].second.mapping().rbegin();
            int64_t dist = (path_chunks[j].second.mapping(0).position().offset()
                            - final_mapping.position().offset()
                            - mapping_from_length(final_mapping));
            if (rev_strand) {
                dist += (graph->get_position_of_step(ref_chunks[i].second)
                         + graph->get_length(graph->get_handle_of_step(ref_chunks[i].second))
                         - graph->get_position_of_step(ref_chunks[j].first)
                         - graph->get_length(graph->get_handle_of_step(ref_chunks[j].first)));
            }
            else {
                dist += (graph->get_position_of_step(ref_chunks[j].first)
                         - graph->get_position_of_step(ref_chunks[i].second));
            }
            return dist;
        };
        
        vector<pair<multipath_alignment_t, pair<step_handle_t, step_handle_t>>> surjected;
        
        // checks whether the end of i is connected to the beginning of j by an edge
        
        
#ifdef debug_spliced_surject
        cerr << "removing any pure insertion path chunks" << endl;
#endif
        
        vector<size_t> insertions_removed(path_chunks.size() + 1, 0);
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            const auto& chunk = path_chunks[i].second;
            bool has_aligned_bases = false;
            for (size_t j = 0; j < chunk.mapping_size() && !has_aligned_bases; ++j) {
                const auto& mapping = chunk.mapping(j);
                for (size_t k = 0; k < mapping.edit_size() && !has_aligned_bases; ++k) {
                    has_aligned_bases = mapping.edit(k).from_length() != 0;
                }
            }
            if (!has_aligned_bases) {
                insertions_removed[i + 1] = insertions_removed[i] + 1;
            }
            else {
                insertions_removed[i + 1] = insertions_removed[i];
                if (insertions_removed[i]) {
                    path_chunks[i - insertions_removed[i]] = std::move(path_chunks[i]);
                    ref_chunks[i - insertions_removed[i]] = std::move(ref_chunks[i]);
                }
            }
        }
        
        if (insertions_removed.back()) {
            path_chunks.resize(path_chunks.size() - insertions_removed.back());
            ref_chunks.resize(path_chunks.size());
            
            // update connections with the new indexes
            size_t connections_removed = 0;
            for (size_t i = 0; i < connections.size(); ++i) {
                auto& connection = connections[i];
                if (insertions_removed[get<0>(connection)] != insertions_removed[get<0>(connection) + 1]
                    || insertions_removed[get<1>(connection)] != insertions_removed[get<1>(connection) + 1]) {
                    ++connections_removed;
                }
                else {
                    get<0>(connection) -= insertions_removed[get<0>(connection)];
                    get<1>(connection) -= insertions_removed[get<1>(connection)];
                    connections[i - connections_removed] = connection;
                }
            }
            
            connections.resize(connections.size() - connections_removed);
        }
        
#ifdef debug_spliced_surject
        cerr << "removed " << insertions_removed.back() << " chunks" << endl;
#endif
        
        if (path_chunks.size() == 1
            && path_chunks.front().first.first == src_sequence.begin()
            && path_chunks.front().first.second == src_sequence.end()) {
            
            // this is an unambiguous surjection, we can skip the hole process
            
            // ugly: we can save a little work by skipping these, since they get copied
            // over in the calling environment anyway
            //surjected.set_sequence(src_sequence);
            //surjected.set_quality(src_quality);
            surjected.emplace_back();
            surjected.front().first.set_mapping_quality(src_mapping_quality);
            
            auto surj_subpath = surjected.front().first.add_subpath();
            *surj_subpath->mutable_path() = std::move(path_chunks.front().second);
            
            Alignment aln;
            aln.set_sequence(src_sequence);
            aln.set_quality(src_quality);
            to_proto_path(surj_subpath->path(), *aln.mutable_path());
            surj_subpath->set_score(get_aligner(!src_quality.empty())->scorer->score_contiguous_alignment(aln));
            
            surjected.front().first.add_start(0);
            
            surjected.front().second = ref_chunks.front();
            
#ifdef debug_spliced_surject
            cerr << "surjection is unambiguous, skipping algorithm:" << endl;
            cerr << debug_string(surjected.front().first) << endl;
#endif
            
            return surjected;
        }
        
#ifdef debug_spliced_surject
        cerr << "checking for need to downsample chunks" << endl;
#endif
        
        downsample_chunks(src_sequence, path_chunks, ref_chunks, connections);
        
#ifdef debug_spliced_surject
        cerr << "checking for need to cut anchors" << endl;
#endif
        
        cut_anchors(rev_strand, path_chunks, ref_chunks, connections);
        
        
#ifdef debug_spliced_surject
        cerr << "making colinearity graph for " << path_chunks.size() << " path chunks" << endl;
#endif
         vector<vector<size_t>> colinear_adj(path_chunks.size());
        
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            for (size_t j = i + 1; j < path_chunks.size(); ++j) {
                if (path_chunks[i].first.second <= path_chunks[j].first.first
                    && path_distance(i, j) >= 0) {
                    // the second one is further along both the read and the path, so it is colinear
                    colinear_adj[i].push_back(j);
                }
            }
        }
        
        // TODO: use tricks from multipath alignment graph to make a smaller initial chunk graph
        
#ifdef debug_spliced_surject
        cerr << "initial graph:" << endl;
        for (size_t i = 0; i < colinear_adj.size(); ++i) {
            cerr << i << ":";
            for (auto j : colinear_adj[i]) {
                cerr << " " << j;
            }
            cerr << endl;
        }
        cerr << "connections:" << endl;
        for (const auto& connection : connections) {
            cerr << get<0>(connection) << " -> " << get<1>(connection) << ", " << get<2>(connection) << endl;
        }
        
        cerr << "computing transitive reduction" << endl;
#endif
        
        // remove transitive edges
        vector<vector<size_t>> colinear_adj_red = transitive_reduction(colinear_adj);
        
#ifdef debug_spliced_surject
        cerr << "reduced graph:" << endl;
        for (size_t i = 0; i < colinear_adj_red.size(); ++i) {
            cerr << i << ":";
            for (auto j : colinear_adj_red[i]) {
                cerr << " " << j;
            }
            cerr << endl;
        }
        
        cerr << "removing dominated path chunks" << endl;
#endif
        
        colinear_adj_red = remove_dominated_chunks(src_sequence, colinear_adj_red, path_chunks, ref_chunks, connections);
        
#ifdef debug_spliced_surject
        cerr << "with dominated chunks removed:" << endl;
        for (size_t i = 0; i < colinear_adj_red.size(); ++i) {
            cerr << i << ":";
            for (auto j : colinear_adj_red[i]) {
                cerr << " " << j;
            }
            cerr << endl;
        }
        cerr << "connections:" << endl;
        for (const auto& connection : connections) {
            cerr << get<0>(connection) << " -> " << get<1>(connection) << ", " << get<2>(connection) << endl;
        }
#endif
        
        // records of (to idx, score, is a connection)
        vector<vector<tuple<size_t, int32_t, bool>>> splice_edges(path_chunks.size());
        
        vector<bool> has_inward_connection(path_chunks.size(), false);
        
        if (!connections.empty()) {
            
            // clear outward edges for chunks that send connections, and record
            // the scored edge
            
#ifdef debug_spliced_surject
            cerr << "handling any connections" << endl;
#endif
            
            unordered_set<pair<size_t, size_t>> connection_set;
            for (const auto& connection : connections) {
                connection_set.emplace(get<0>(connection), get<1>(connection));
            }
            
            for (const auto& connection : connections) {
                splice_edges[get<0>(connection)].emplace_back(get<1>(connection), get<2>(connection), true);
                has_inward_connection[get<1>(connection)] = true;
                // move direct adjacency edges out of this node to the splice edges (unless they correspond to the
                // the connection itself).
                for (auto target : colinear_adj_red[get<0>(connection)]) {
                    if (!connection_set.count(make_pair(get<0>(connection), target))
                        && path_chunks[get<0>(connection)].first.second == path_chunks[target].first.first
                        && path_distance(get<0>(connection), target) == 0) {
                        // TODO: why do we find directly abutting connections in the first place?
                        splice_edges[get<0>(connection)].emplace_back(target, 0, false);
                    }
                }
                colinear_adj_red[get<0>(connection)].clear();
            }
            
            
            // move inward exactly abutting edges for path chunks that receive connections into the splice edges
            // and clear the rest
            for (auto& adj : colinear_adj_red) {
                for (size_t i = 0; i < adj.size();) {
                    if (has_inward_connection[adj[i]]) {
                        if (!connection_set.count(make_pair(i, adj[i]))
                            && path_chunks[i].first.second == path_chunks[adj[i]].first.first
                            && path_distance(i, adj[i]) == 0) {
                            splice_edges[i].emplace_back(adj[i], 0, false);
                        }
                        adj[i] = adj.back();
                        adj.pop_back();
                    }
                    else {
                        ++i;
                    }
                }
            }
            
#ifdef debug_spliced_surject
            cerr << "after moving connections out of the colinearity graph:" << endl;
            for (size_t i = 0; i < colinear_adj_red.size(); ++i) {
                cerr << i << ":";
                for (auto j : colinear_adj_red[i]) {
                    cerr << " " << j;
                }
                cerr << endl;
            }
            cerr << "splice graph:" << endl;
            for (size_t i = 0; i < splice_edges.size(); ++i) {
                cerr << i << ":";
                for (auto edge : splice_edges[i]) {
                    cerr << " (" << get<0>(edge) << ", " << get<1>(edge) << ", " << get<2>(edge) << ")";
                }
                cerr << endl;
            }
#endif
        }
        
        
        if (deletions_as_splices) {
            
            // look for constrictions and move them into the splice edges iteratively
            // (some edges that are not originally constrictions can become constrictions
            // once other constriction edges are removed, which separates the component)
            
            bool removed_edges = true;
            while (removed_edges) {
                removed_edges = false;
                
#ifdef debug_spliced_surject
                cerr << "finding constrictions" << endl;
#endif
                
                // find bicliques that constrict the colinearity graph
                auto constrictions = find_constriction_bicliques(colinear_adj_red, src_sequence,
                                                                 src_quality, path_chunks,
                                                                 ref_chunks, connections);
                
#ifdef debug_spliced_surject
                cerr << "found " << constrictions.size() << " constriction bicliques:" << endl;
                for (auto& constriction : constrictions) {
                    cerr << "left:" << endl;
                    for (auto i : constriction.first) {
                        cerr << "\t" << i << endl;
                    }
                    cerr << "right:" << endl;
                    for (auto i : constriction.second) {
                        cerr << "\t" << i << endl;
                    }
                }
#endif
                
                // if any constrictions correspond to pure deletions, remove them from the colineary
                // graph and record them as splice edges
                
                for (const auto& constriction : constrictions) {
                    
                    vector<tuple<size_t, size_t, int64_t>> new_edges;
                    bool includes_splice = false;
                    for (auto i : constriction.first) {
                        if (colinear_adj_red[i].empty()) {
                            // the edges have been cleared when incorporating a connection
                            continue;
                        }
                        for (auto j : constriction.second) {
                            if (has_inward_connection[j]) {
                                // backward edgs have been removed
                                continue;
                            }
                            int64_t dist = path_distance(i, j);
                            int64_t score;
                            if (dist >= min_splice_length) {
                                includes_splice = true;
                                score = 0;
                            }
                            else {
                                score = get_aligner(!src_quality.empty())->scorer->score_gap(dist);
                            }
                            
#ifdef debug_spliced_surject
                            cerr << "deletion of length " << dist << " from " << i << " to " << j << " is recorded as part of a splice biclique, and given score " << score << endl;
#endif
                            
                            new_edges.emplace_back(i, j, score);
                        }
                    }
                    if (includes_splice) {
                        removed_edges = true;
                        // remove the colinearity edges
                        for (auto i : constriction.first) {
                            colinear_adj_red[i].clear();
                        }
                        // transfer them to splice edges
                        for (const auto& edge : new_edges) {
                            splice_edges[get<0>(edge)].emplace_back(get<1>(edge), get<2>(edge), false);
                        }
                    }
#ifdef debug_spliced_surject
                    else {
                        cerr << "actually did find any splice edges, not moving edges to the splice graph" <<  endl;
                    }
#endif
                }
                
                
#ifdef debug_spliced_surject
                cerr << "after removing long constriction deletions:" << endl;
                for (size_t i = 0; i < colinear_adj_red.size(); ++i) {
                    cerr << i << ":";
                    for (auto j : colinear_adj_red[i]) {
                        cerr << " " << j;
                    }
                    cerr << endl;
                }
                cerr << "splice graph:" << endl;
                for (size_t i = 0; i < splice_edges.size(); ++i) {
                    cerr << i << ":";
                    for (auto edge : splice_edges[i]) {
                        cerr << " (" << get<0>(edge) << ", " << get<1>(edge) << ", " << get<2>(edge) << ")";
                    }
                    cerr << endl;
                }
#endif
                
            }
        }
        
#ifdef debug_spliced_surject
        cerr << "computing constriction components" << endl;
#endif
      
        // find the connected components in the graph with the splice edges removed
        size_t num_comps = 0;
        vector<size_t> constriction_comps = connected_components(colinear_adj_red,
                                                                 reverse_adjacencies(colinear_adj_red),
                                                                 &num_comps);
        vector<vector<size_t>> comp_groups(num_comps);
        for (size_t i = 0; i < constriction_comps.size(); ++i) {
            comp_groups[constriction_comps[i]].push_back(i);
        }
        
#ifdef debug_spliced_surject
        for (size_t i = 0; i < comp_groups.size(); ++i) {
            cerr << "group " << i << ":";
            for (auto j : comp_groups[i]) {
                cerr << " " << j;
            }
            cerr << endl;
        }
#endif
        
        prune_unconnectable(colinear_adj_red, splice_edges, constriction_comps, comp_groups,
                            path_chunks, ref_chunks);
        
#ifdef debug_spliced_surject
        cerr << "groups after pruning unconnectable" << endl;
        for (size_t i = 0; i < comp_groups.size(); ++i) {
            cerr << "group " << i << ":";
            for (auto j : comp_groups[i]) {
                cerr << " " << j;
            }
            cerr << endl;
        }
#endif
        
        
        // convert the splice edges into edges between the components and identify sources/sinks
        vector<bool> comp_is_source(comp_groups.size(), true);
        vector<vector<tuple<size_t, int32_t, bool>>> comp_group_edges(comp_groups.size());
        for (size_t i = 0; i < splice_edges.size(); ++i) {
            for (auto& edge : splice_edges[i]) {
                if (constriction_comps[i] < constriction_comps[get<0>(edge)]) {
                    comp_group_edges[constriction_comps[i]].emplace_back(constriction_comps[get<0>(edge)],
                                                                         get<1>(edge), get<2>(edge));
                    comp_is_source[constriction_comps[get<0>(edge)]] = false;
                }
            }
        }
        
        
#ifdef debug_spliced_surject
        cerr << "component group edges:" << endl;
        for (size_t i = 0; i < comp_group_edges.size(); ++i) {
            cerr << i << ":";
            for (auto edge : comp_group_edges[i]) {
                cerr << " (" << get<0>(edge) << ", " << get<1>(edge) << ", " << get<2>(edge) << ")";
            }
            cerr << endl;
        }
#endif
        
#ifdef debug_spliced_surject
        cerr << "surjecting " << comp_groups.size() << " constriction sections" << endl;
#endif
        
        vector<pair<Alignment, pair<step_handle_t, step_handle_t>>> sections;
        
        // adjacent values are the range of copies of the section
        vector<vector<size_t>> copy_range(comp_groups.size());
        // the index of the component group for each copy
        vector<pair<size_t, size_t>> original_copy;
        original_copy.reserve(comp_groups.size());
        // supplementary alignments within a group may not be able to send or receive edges
        vector<bool> accepts_edges;
        vector<bool> sends_edges;
        accepts_edges.reserve(comp_groups.size());
        sends_edges.reserve(comp_groups.size());
        
        vector<pair<string::const_iterator, string::const_iterator>> read_ranges(comp_groups.size());
        
        for (size_t i = 0; i < comp_groups.size(); ++i) {
            auto& read_range = read_ranges[i];
            vector<path_chunk_t> section_path_chunks;
            vector<pair<step_handle_t, step_handle_t>> section_ref_chunks;
                                    
            vector<size_t>& group = comp_groups[i];
                        
            // the other end points are determine by how the portion of the
            for (size_t j = 0; j < group.size(); ++j) {
                
                section_path_chunks.push_back(path_chunks[group[j]]);
                section_ref_chunks.push_back(ref_chunks[group[j]]);
                
                if (j == 0 || read_range.first > path_chunks[group[j]].first.first) {
                    read_range.first = path_chunks[group[j]].first.first;
                }
                if (j == 0 || read_range.second < path_chunks[group[j]].first.second) {
                    read_range.second = path_chunks[group[j]].first.second;
                }
            }
            
            // sources/sinks align all the way to the end
            if (comp_is_source[i]) {
                read_range.first = src_sequence.begin();
            }
            if (comp_group_edges[i].empty()) {
                read_range.second = src_sequence.end();
            }
            
            // make a dummy alignment with the relevant portion of the sequence
            Alignment section_source;
            *section_source.mutable_sequence() = string(read_range.first, read_range.second);
            if (!src_quality.empty()) {
                *section_source.mutable_quality() = string(src_quality.begin() + (read_range.first - src_sequence.begin()),
                                                           src_quality.begin() + (read_range.second - src_sequence.begin()));
            }
#if defined(debug_always_warn_on_too_long) || defined(debug_validate_anchored_multipath_alignment)
            // give it the full sequence as a name so we can see it later
            section_source.set_name(src_sequence);
#endif
            
            // update the path chunk ranges to point into the dummy section read
            for (size_t j = 0; j < section_path_chunks.size(); ++j) {
                auto& chunk_range = section_path_chunks[j].first;
                chunk_range.first = section_source.sequence().begin() + (chunk_range.first - read_range.first);
                chunk_range.second = section_source.sequence().begin() + (chunk_range.second - read_range.first);
            }
            
#ifdef debug_spliced_surject
            cerr << "surjecting section " << i << ": " << pb2json(section_source) << endl;
            cerr << "consists of " << section_path_chunks.size() << " path chunks" << endl;
#endif
            
            // perform a full length surjection within the section
            vector<vector<pair<step_handle_t, step_handle_t>>> all_path_ranges;
            auto section_suppls = realigning_surject(graph,
                                                     section_source,
                                                     path_handle,
                                                     rev_strand,
                                                     section_path_chunks,
                                                     section_ref_chunks,
                                                     true,                          // allow negative scores (global)
                                                     true,                          // preserve N alignments
                                                     !comp_group_edges[i].empty(),  // sinks are anchors
                                                     !comp_is_source[i],            // sources are anchors
                                                     &all_path_ranges,
                                                     src_sequence.size());
            
#ifdef debug_spliced_surject
            cerr << "spliced section returned " << section_suppls.size() << " alignments" << endl;
            for (const auto& suppl : section_suppls) {
                int64_t pos1 = -1, pos2 = -1;
                if (suppl.second.first != graph->path_end(path_handle) && suppl.second.first != graph->path_front_end(path_handle)) {
                    pos1 = graph->get_position_of_step(suppl.second.first);
                }
                if (suppl.second.second != graph->path_end(path_handle) && suppl.second.second != graph->path_front_end(path_handle)) {
                    pos2 = graph->get_position_of_step(suppl.second.second);
                }
                cerr << pos1 << " - " << pos2 << endl;
                cerr << pb2json(suppl.first) << endl;
            }
#endif
            copy_range[i].resize(section_suppls.size() + 1, 0);
            if (i > 0) {
                copy_range[i][0] = copy_range[i - 1].back();
            }
            for (size_t j = 0; j < section_suppls.size(); ++j) {
                if (!section_suppls[j].first.has_path() || section_suppls[j].first.path().mapping_size() == 0) {
                    // surject failed on this section
                    copy_range[i][j + 1] = copy_range[i][j];
                    continue;
                }
                
                bool suppl_accepts_edges = (softclip_start(section_suppls[j].first) == 0);
                bool suppl_sends_edges = (softclip_end(section_suppls[j].first) == 0);
                
                for (size_t k = 0; k < all_path_ranges[j].size(); ++k) {
                    sections.emplace_back(section_suppls[j].first, all_path_ranges[j][k]);
                    original_copy.emplace_back(i, j);
                    accepts_edges.push_back(suppl_accepts_edges);
                    sends_edges.push_back(suppl_sends_edges);
                }
                // we will always include at least a sentinel
                copy_range[i][j + 1] = copy_range[i][j] + max<size_t>(all_path_ranges[j].size(), 1);
                
#ifdef debug_spliced_surject
                cerr << "on supplementary " << j << " found " << all_path_ranges[j].size() << " path locations, recording in section copy interval " << copy_range[i][j] << ":" << copy_range[i][j + 1] << endl;
#endif
            
                // remove any extraneous full length bonuses
                // TODO: technically, this can give a non-optimal alignment because it's post hoc to the dynamic programming
                const auto& aligner = *get_aligner(!src_quality.empty());
                for (size_t k = copy_range[i][j], n = copy_range[i][j + 1]; k < n; ++k) {
                    if (sections[k].first.path().mapping_size() != 0) {
                        if (read_range.first != src_sequence.begin()) {
                            if (sections[k].first.path().mapping(0).edit(0).from_length() > 0) {
                                sections[k].first.set_score(sections[k].first.score()
                                                            - aligner.scorer->score_full_length_bonus(true, section_source));
                            }
                        }
                        if (read_range.second != src_sequence.end()) {
                            const Mapping& m = sections[k].first.path().mapping(0);
                            if (m.edit(m.edit_size() - 1).from_length() > 0) {
                                sections[k].first.set_score(sections[k].first.score()
                                                            - aligner.scorer->score_full_length_bonus(false, section_source));
                            }
                        }
                    }
                }
                
#ifdef debug_spliced_surject
                cerr << "surjected section " << i << ", supplementary " << j << " after score adjustment: " << pb2json(sections.back().first) << endl;
                if (sections.back().first.path().mapping_size() == 0) {
                    cerr << "null alignment has no path range" << endl;
                }
                else {
                    cerr << "path ranges:" << endl;
                    for (auto path_range : all_path_ranges[j]) {
                        cerr << graph->get_id(graph->get_handle_of_step(path_range.first)) << " " << graph->get_is_reverse(graph->get_handle_of_step(path_range.first)) << " " << graph->get_position_of_step(path_range.first) << " : " << graph->get_id(graph->get_handle_of_step(path_range.second)) << " " << graph->get_is_reverse(graph->get_handle_of_step(path_range.second)) << " " << graph->get_position_of_step(path_range.second) << endl;
                    }
                }
#endif
            }
        }
        
        // distance between the path ranges of two sections
        // assumes direct adjacency over an edge, but this may not be true in the case of a connection
        // TODO: repetitive with path_distance
        auto section_path_dist = [&](size_t i, size_t j) -> int64_t {
            pos_t pos1 = final_position(sections[i].first.path());
            pos_t pos2 = initial_position(sections[j].first.path());
            step_handle_t step1 = sections[i].second.second;
            step_handle_t step2 = sections[j].second.first;
            if (rev_strand) {
                return (graph->get_position_of_step(step1)
                        + graph->get_length(graph->get_handle_of_step(step1))
                        - graph->get_position_of_step(step2)
                        - graph->get_length(graph->get_handle_of_step(step2))
                        + offset(pos2)
                        - offset(pos1));
            }
            else {
                return (graph->get_position_of_step(step2)
                        - graph->get_position_of_step(step1)
                        + offset(pos2)
                        - offset(pos1));
            }
        };
        
#ifdef debug_spliced_surject
        cerr << "computing optimal combination of sections over section graph" << endl;
        
        cerr << "copy range array:" << endl;
        for (const auto& row : copy_range) {
            for (auto i : row) {
                cerr << "\t" << i;
            }
            cerr << endl;
        }
        cerr << "original copy array:" << endl;
        for (auto ij : original_copy) {
            cerr << "\t" << ij.first << ", " << ij.second << endl;
        }
        cerr << "graph structure:" << endl;
        for (size_t i = 0; i < sections.size(); ++i) {
            cerr << i << " (original " << original_copy[i].first << "," << original_copy[i].second;
            if (sections[i].first.path().mapping_size() != 0) {
                cerr << " at " << graph->get_position_of_step(sections[i].second.first) << " - " << graph->get_position_of_step(sections[i].second.second);
            }
            cerr << "), sends comp group edges? " << sends_edges[i] << ", accepts comp group edges? " << accepts_edges[i] << ":" << endl;
            for (size_t j = copy_range[original_copy[i].first][original_copy[i].second + 1], n = copy_range[original_copy[i].first].back(); j < n; ++j) {
                if (sections[i].first.sequence().size() - softclip_end(sections[i].first) <= softclip_start(sections[j].first) + disjoint_interval_allowable_overlap) {
                    cerr << "\t-> " << j << ", inter-suppl edge, read dist " << (softclip_start(sections[j].first) + softclip_end(sections[i].first) - sections[i].first.sequence().size()) << endl;
                }
            }
            if (sends_edges[i]) {
                for (auto& edge : comp_group_edges[original_copy[i].first]) {
                    for (size_t j = copy_range[get<0>(edge)].front(), n = copy_range[get<0>(edge)].back(); j < n; ++j) {
                        if (!accepts_edges[j]) {
                            continue;
                        }
                        if (sections[j].first.path().mapping_size() == 0) {
                            cerr << "\tX " << j << " (null section)" << endl;
                            continue;
                        }
                        auto d = section_path_dist(i, j);
                        if (d >= 0) {
                            cerr << "\t-> " << j << ", dist " << d << ", score " << get<1>(edge) << ", connection? " << get<2>(edge) << endl;
                        }
                        else {
                            cerr << "\tX " << j << " (noncolinear, dist " << d << ")" << endl;
                        }
                    }
                }
            }
        }
#endif
        
        // now we find use dynamic programming to find the best alignment across chunks
        
        // pairs of (section index, edge index)
        vector<pair<int64_t, int64_t>> backpointer(sections.size(), pair<int64_t, int64_t>(-1, -1));
        vector<int32_t> score_dp(sections.size(), numeric_limits<int32_t>::min());
        
        // initialize the scores at sources or at any section if we're doing subpath
        // local alignments (i.e. not allowing negative scores)
        for (size_t i = 0; i < sections.size(); ++i) {
            if (!allow_negative_scores || comp_is_source[original_copy[i].first]) {
                score_dp[i] = sections[i].first.score();
            }
        }
        
        // do the dynamic programming
        for (size_t i = 0; i < comp_groups.size(); ++i) {

            for (size_t j = copy_range[i][0], m = copy_range[i][copy_range[i].size() - 2]; j < m; ++j) {

                if (sections[j].first.path().mapping_size() == 0) {
                    // this section failed to project
                    continue;
                }

                // connections between supplementary alignments within its own component
                for (size_t k = copy_range[i][original_copy[j].second + 1], n = copy_range[i].back(); k < n; ++k) {
#ifdef debug_spliced_surject
                    cerr << "checking for edge between supplementaries at " << j << " and " << k << " with softclips " << softclip_start(sections[j].first) << "/" << softclip_end(sections[j].first) << ", " << softclip_start(sections[k].first) << "/" << softclip_end(sections[k].first) << endl;
#endif

                    if (softclip_start(sections[k].first) > softclip_start(sections[j].first) &&
                        softclip_end(sections[k].first) < softclip_end(sections[j].first)) {
                        // these cover colinear intervals of the read
                        
                        // TODO: this is an approximate cost, but we could probably make it more precise
                        int64_t overlap = sections[j].first.sequence().size() - softclip_end(sections[j].first) - softclip_start(sections[k].first);
                        int32_t score_penalty = overlap > 0 ? get_aligner(!src_quality.empty())->scorer->match * overlap : 0;
                        // note: we don't enforce colinearity here, since these edges would trigger supplementary alignments
                        int32_t extended_score = score_dp[j] - score_penalty + sections[k].first.score();
#ifdef debug_spliced_surject
                        cerr << "extending across inter-supplementary edge from component " << i << " section copy index " << j << " (DP score " << score_dp[i] << ") with score of " << extended_score << " to copy index " << k << " (DP score " << score_dp[k] << ")" << endl;
#endif
                        if (extended_score > score_dp[k]) {
                            score_dp[k] = extended_score;
                            backpointer[k].first = j;
                            backpointer[k].second = -1; // the "edge" here is implicit
                        }
                        // TODO: should I add a tie-breaking condition like the one for non-supplementary edges?
                    }
                }
            }

            // edges between components
            auto& edges = comp_group_edges[i];
            for (size_t l = 0; l < edges.size(); ++l) {
                
                auto& edge = edges[l];
                
                for (size_t j = copy_range[i].front(), m = copy_range[i].back(); j < m; ++j) {
                    
                    if (sections[j].first.path().mapping_size() == 0 || !sends_edges[j]) {
                        // this section failed to project or is a mid-supplementary alignment
                        continue;
                    }
                    for (size_t k = copy_range[get<0>(edge)].front(), n = copy_range[get<0>(edge)].back(); k < n; ++k) {
                        
                        if (sections[k].first.path().mapping_size() == 0 || !accepts_edges[k]) {
                            // next section failed to project or is a mid-supplementary alignment
                            continue;
                        }
                        
                        int32_t extended_score = score_dp[j] + get<1>(edge) + sections[k].first.score();
                        
                        int64_t dist = section_path_dist(j, k);
#ifdef debug_spliced_surject
                        cerr << "extending from component " << i << " section copy index " << j << " (DP score " << score_dp[i] << ") with score of " << extended_score << " to " << get<0>(edge) << " section copy index " << k << " (DP score " << score_dp[get<0>(edge)] << ") dist " << dist << endl;
#endif
                        if (dist < 0) {
#ifdef debug_spliced_surject
                            cerr << "the sections are not colinear along the path" << endl;
#endif
                            continue;
                        }
                        
                        // break ties in favor of the closer exon
                        if (extended_score > score_dp[k] ||
                            (extended_score == score_dp[k]
                             && sections[j].first.path().mapping_size() != 0
                             && sections[k].first.path().mapping_size() != 0
                             && backpointer[k].first >= 0
                             && dist < section_path_dist(backpointer[k].first, k))) {
                            
                            score_dp[k] = extended_score;
                            backpointer[k].first = j;
                            backpointer[k].second = l;
                        }
                        
                    }
                }
            }
        }
        
#ifdef debug_spliced_surject
        cerr << "results of DP:" << endl;
        for (size_t i = 0; i < backpointer.size(); ++i) {
            cerr << i << ":\t" << score_dp[i] << "\t" << backpointer[i].first << " " << backpointer[i].second << endl;
        }
#endif
        
        // find the maximum, subject to full length requirements
        vector<vector<size_t>> tracebacks(1, {size_t(-1)});
        int32_t max_score = numeric_limits<int32_t>::min();
        for (size_t i = 0; i < score_dp.size(); ++i) {
            if (!allow_negative_scores || comp_group_edges[original_copy[i].first].empty()) {
                if (score_dp[i] > max_score) {
                    max_score = score_dp[i];
                    tracebacks[0][0] = i;
                }
                else if (score_dp[i] == max_score
                         && backpointer[i].first != -1
                         && tracebacks[0][0] != -1
                         && backpointer[tracebacks[0][0]].first != -1
                         && original_copy[i].first != original_copy[tracebacks[0][0]].first
                         && section_path_dist(backpointer[i].first, i) < section_path_dist(backpointer[tracebacks[0][0]].first, tracebacks[0][0])) {
                    // break ties in favor of exon with closer connection
                    tracebacks[0][0] = i;
                }
            }
        }
        
        if (tracebacks.front().front() != -1) {
            // we got a legal traceback
            
            // follow the back pointers
            while (backpointer[tracebacks.back().back()].first != -1) {
                size_t here = tracebacks.back().back();
                if (original_copy[here].first == original_copy[backpointer[here].first].first) {
                    // crossing a boundary between supplementary alignments from an exon, start a new traceback
                    tracebacks.emplace_back();
                }
                tracebacks.back().push_back(backpointer[here].first);
            }
            
            // convert into alignment
            surjected.resize(tracebacks.size());
            for (size_t i = 0; i < tracebacks.size(); ++i) {
                
                auto& surj = surjected[i];
                const auto& traceback = tracebacks[i];
                
#ifdef debug_spliced_surject
                cerr << "combining " << traceback.size() << " sections into surjected alignment" << endl;
                for (int64_t i = traceback.size() - 1; i >= 0; --i) {
                    cerr << "\t" << traceback[i] << endl;
                }
#endif
                surj.second.first = sections[traceback.back()].second.first;
                surj.second.second = sections[traceback.front()].second.second;
                
                // make an alignment to build out the path in
                surj.first.set_sequence(src_sequence);
                surj.first.set_quality(src_quality);
                surj.first.set_mapping_quality(src_mapping_quality);
                
                // FIXME: add softclips if the read ranges don't cover the whole alignment
                
                subpath_t* prev_subpath = nullptr;
                for (int64_t i = traceback.size() - 1; i >= 0; --i) {
                    
                    size_t section_idx = traceback[i];
                    const Path& copy_path = sections[section_idx].first.path();
                    
                    if (copy_path.mapping_size() == 0) {
                        // the DP chose a segment that was unsurjectable
                        surj.second.first = surj.second.second = graph->path_end(path_handle);
                        surj.first = make_null_mp_alignment(src_sequence, src_quality);
                        break;
                    }
                    
#ifdef debug_spliced_surject
                    cerr << "appending path section " << pb2json(copy_path) << endl;
#endif
                    if (copy_path.mapping_size() == 0) {
                        // this happens if the surjected section is a pure deletion, we can just skip it
                        continue;
                    }
                    
                    if (i != traceback.size() - 1) {
                        // make an edge back to the previous section
                        
                        // get the edge between these sections that the DP used
                        size_t prev_idx = traceback[i + 1];
                        auto& edge = comp_group_edges[original_copy[prev_idx].first][backpointer[section_idx].second];
                        
                        if (get<2>(edge)) {
                            // this is from a connection
                            auto connection = prev_subpath->add_connection();
                            connection->set_next(surj.first.subpath_size());
                            connection->set_score(get<1>(edge));
                        }
                        else {
                            // this is from a constriction or a preserved edge around a connection
                            prev_subpath->add_next(surj.first.subpath_size());
                        }
                    }
                    // TODO: merge adjacent mappings across subpaths
                    
                    // make a new subpath to hold the this path section
                    auto surj_subpath = surj.first.add_subpath();
                    surj_subpath->set_score(sections[section_idx].first.score());
                    from_proto_path(copy_path, *surj_subpath->mutable_path());
                    
                    prev_subpath = surj_subpath;
                }
                
                // since the mp aln is a non-branching path, this is always the only start
                if (surj.first.subpath_size() != 0) {
                    surj.first.add_start(0);
                }
                
                // add the necessary softclips to finish out supplementary alignments
                if (read_ranges[original_copy[traceback.back()].first].first != src_sequence.begin()) {
                    // incomplete at beginning
                    size_t clip_len = read_ranges[original_copy[traceback.back()].first].first - src_sequence.begin();
                    auto mapping = surj.first.mutable_subpath(0)->mutable_path()->mutable_mapping(0);
                    if (mapping->edit(0).from_length() == 0) {
                        // extend existing soft clip
                        auto edit = mapping->mutable_edit(0);
                        edit->set_sequence(src_sequence.substr(0, clip_len) + edit->sequence());
                        edit->set_to_length(edit->sequence().size());
                    }
                    else {
                        // new soft clip
                        mapping->mutable_edit()->insert(mapping->mutable_edit()->begin(), edit_t());
                        auto edit = mapping->mutable_edit(0);
                        edit->set_from_length(0);
                        edit->set_to_length(clip_len);
                        edit->set_sequence(src_sequence.substr(0, clip_len));
                    }
                }
                if (read_ranges[original_copy[traceback.front()].first].second != src_sequence.end()) {
                    // incomplete at end
                    size_t clip_len = src_sequence.end() - read_ranges[original_copy[traceback.front()].first].second;
                    auto path = surj.first.mutable_subpath(surj.first.subpath_size() - 1)->mutable_path();
                    auto mapping = path->mutable_mapping(path->mapping_size() - 1);
                    if (mapping->edit().back().from_length() == 0) {
                        // extend existing soft clip
                        auto edit = mapping->mutable_edit(mapping->edit_size() - 1);
                        edit->set_sequence(edit->sequence() + src_sequence.substr(src_sequence.size() - clip_len, clip_len));
                        edit->set_to_length(edit->sequence().size());
                    }
                    else {
                        // new soft clip
                        auto edit = mapping->add_edit();
                        edit->set_from_length(0);
                        edit->set_to_length(clip_len);
                        edit->set_sequence(src_sequence.substr(src_sequence.size() - clip_len, clip_len));
                    }
                }
                
#ifdef debug_spliced_surject
                cerr << "final spliced surjection " << debug_string(surj.first) << endl;
#endif
            }
        }
        else {
#ifdef debug_spliced_surject
            cerr << "traceback is empty" << endl;
#endif
            // sentinel for unmapped
            surjected.emplace_back(make_null_mp_alignment(src_sequence, src_quality),
                                   make_pair(graph->path_end(path_handle), graph->path_end(path_handle)));
        }
        
        // make sure we only return an unmapped read when necessary
        bool have_mapped = false;
        for (size_t i = 0; i < surjected.size() && !have_mapped; ++i) {
            have_mapped = (surjected[i].first.subpath_size() != 0);
        }
        if (have_mapped) {
            // get rid of unmapped
            surjected.resize(remove_if(surjected.begin(), surjected.end(),
                                       [&](const decltype(surjected)::value_type& a) {
                return a.first.subpath_size() == 0;
            }) - surjected.begin());
        }
        else {
            // only keep one sentinel for unmapped
            surjected.resize(1);
        }
        
#ifdef debug_spliced_surject
            cerr << "returning " << surjected.size() << " multipath alignments" << endl;
#endif
        
        return surjected;
    }

    vector<pair<Alignment, pair<step_handle_t, step_handle_t>>>
    Surjector::realigning_surject(const PathPositionHandleGraph* path_position_graph, const Alignment& source,
                                  const path_handle_t& path_handle, bool rev_strand, const vector<path_chunk_t>& path_chunks,
                                  const vector<pair<step_handle_t, step_handle_t>>& ref_chunks, bool allow_negative_scores,
                                  bool preserve_N_alignments, bool sinks_are_anchors, bool sources_are_anchors,
                                  vector<vector<pair<step_handle_t, step_handle_t>>>* all_path_ranges_out,
                                  size_t override_read_length) const {
        
#ifdef debug_anchored_surject
        cerr << "using overlap chunks on path " << graph->get_path_name(path_handle) << " strand " << rev_strand << ", performing realigning surjection" << endl;
        cerr << "chunks:" << endl;
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            cerr << "\t" << string(path_chunks[i].first.first, path_chunks[i].first.second) << ", " << debug_string(path_chunks[i].second) << endl;
        }
#endif
        
        // the alignments we will fill out
        vector<pair<Alignment, pair<step_handle_t, step_handle_t>>> surjected;
        
        // find the end-inclusive intervals of the ref path we need to consider
        // TODO: Is this right without report_supplementary? A read across a
        // deletion longer than the gap is split here, and choose_primary()
        // then drops the smaller piece instead of keeping the deletion.
        size_t interval_gap = min(max_disjoint_gap,
                                  max<size_t>(min_disjoint_gap, read_length_prop_disjoint_gap * (override_read_length ? override_read_length : source.sequence().size())));
        auto ref_path_intervals = compute_disjoint_path_intervals(path_position_graph, source,
                                                                  path_handle, rev_strand,
                                                                  path_chunks, ref_chunks,
                                                                  sources_are_anchors, sinks_are_anchors,
                                                                  interval_gap);
        
#ifdef debug_anchored_surject
        cerr << "assign chunks to intervals:" << endl;
        for (const auto& ref_path_interval : ref_path_intervals) {
            cerr << get<0>(ref_path_interval) << "-" << get<1>(ref_path_interval) << ":";
            for (size_t i = 0; i < get<2>(ref_path_interval).size(); ++i) {
                if (i) {
                    cerr << ',';
                }
                cerr << ' ' << get<2>(ref_path_interval)[i];
            }
            cerr << endl;
        }
#endif
        
        // having a buffer helps ensure that we get the correct anchoring position for some edge cases
        // of a full deletion that occurs on a node boundary
        for (size_t i = 0; i < ref_path_intervals.size(); ++i) {
            auto& ref_path_interval = ref_path_intervals[i];
            if (get<0>(ref_path_interval) > 0) {
                --get<0>(ref_path_interval);
            }
            if (get<1>(ref_path_interval) + 1 < path_position_graph->get_path_length(path_handle)) {
                ++get<1>(ref_path_interval);
            }
        }
        
        surjected.reserve(ref_path_intervals.size());
        
        if (path_chunks.size() == 0) {
#ifdef debug_anchored_surject
            cerr << "no path chunks provided, surjecting as unmapped" << endl;
#endif
            // Leave surjected path empty
            surjected.emplace_back();
            surjected.back().first.set_sequence(source.sequence());
            surjected.back().first.set_quality(source.quality());
        }
        else if (path_chunks.size() == 1 && ref_path_intervals.size() == 1
            && path_chunks.front().first.first == source.sequence().begin()
            && path_chunks.front().first.second == source.sequence().end()) {
#ifdef debug_anchored_surject
            cerr << "path chunk already constitutes a full alignment, skipping realignment" << endl;
#endif
            
            // nothing to re-align, just copy it over
            surjected.emplace_back();
            surjected.back().first.set_sequence(source.sequence());
            surjected.back().first.set_quality(source.quality());
            to_proto_path(path_chunks.front().second, *surjected.back().first.mutable_path());
            surjected.back().first.set_score(get_aligner(!source.quality().empty())->scorer->score_contiguous_alignment(surjected.back().first));
            surjected.back().second = ref_chunks.front();
            if (all_path_ranges_out) {
                all_path_ranges_out->emplace_back();
                all_path_ranges_out->back().push_back(ref_chunks.front());
            }
        }
        else {
            // we're going to have to realign some portions
                        
            // find the read intervals corresponding to each ref interval
            vector<pair<string::const_iterator, string::const_iterator>> read_intervals;
            read_intervals.reserve(ref_path_intervals.size());
            for (const auto& ref_path_interval : ref_path_intervals) {
                read_intervals.emplace_back(path_chunks[get<2>(ref_path_interval).front()].first);
                for (size_t i = 1; i < get<2>(ref_path_interval).size(); ++i) {
                    const auto& chunk_interval = path_chunks[get<2>(ref_path_interval)[i]].first;
                    read_intervals.back().first = min(read_intervals.back().first, chunk_interval.first);
                    read_intervals.back().second = max(read_intervals.back().second, chunk_interval.second);
                }
            }
            
            // order the intervals by their read interval
            {
                auto order = range_vector(read_intervals.size());
                sort(order.begin(), order.end(), [&](size_t i, size_t j) { return read_intervals[i] < read_intervals[j]; });
                vector<size_t> index(order.size());
                for (size_t i = 0; i < order.size(); ++i) {
                    index[order[i]] = i;
                }
                for (size_t i = 0; i < read_intervals.size(); ++i) {
                    while (index[i] != i) {
                        std::swap(read_intervals[index[i]], read_intervals[i]);
                        std::swap(ref_path_intervals[index[i]], ref_path_intervals[i]);
                        std::swap(index[index[i]], index[i]);
                    }
                }
            }
            
            // check if the ref intervals also correspond to read intervals
            bool disjoint_increasing = true;
            for (size_t i = 1; i < read_intervals.size(); ++i) {
                if (read_intervals[i - 1].second - read_intervals[i].first > disjoint_interval_allowable_overlap) {
                    disjoint_increasing = false;
                    break;
                }
            }
#ifdef debug_anchored_surject
            if (disjoint_increasing) {
                cerr << "intervals are approximately disjoint and monotonic" << endl;
            }
#endif

            
            for (size_t interval_idx = 0; interval_idx < ref_path_intervals.size(); ++interval_idx) {
                
                auto ref_path_interval = ref_path_intervals[interval_idx];
                auto ref_interval_begin = get<0>(ref_path_interval);
                auto ref_interval_end = get<1>(ref_path_interval);
                
                surjected.emplace_back();
                auto& surjected_aln = surjected.back().first;
                auto& path_range_out = surjected.back().second;
                
                if (all_path_ranges_out) {
                    all_path_ranges_out->emplace_back();
                }
                
#ifdef debug_anchored_surject
                cerr << "ref path interval " << interval_idx << " of " << ref_path_intervals.size() << " is " << ref_interval_begin << ":" << ref_interval_end << " on path of length " << path_position_graph->get_path_length(path_handle) << endl;
#endif
                
                // If we put in path chunks we need to have ended up with a
                // nonempty path interval that they cover.
                assert(ref_interval_begin <= ref_interval_end);
                
                // get the path graph corresponding to this interval
                step_handle_t begin = graph->get_step_at_position(path_handle, ref_interval_begin);
                step_handle_t end = graph->get_step_at_position(path_handle, ref_interval_end);
                if (graph->get_position_of_step(end) <= ref_interval_end && end != graph->path_end(path_handle)) {
                    // we actually want part of this step too, so we use the next one as the end iterator
                    end = graph->get_next_step(end);
                }
                SubpathOverlay path_graph(path_position_graph, begin, end);
                
                // choose an orientation for the path graph
                ReverseGraph rev_comp_path_graph(&path_graph, true);
                IdentityOverlay identity_path_graph(&path_graph);
                ExpandingOverlayGraph* aln_graph;
                if (rev_strand) {
                    aln_graph = &rev_comp_path_graph;
                }
                else {
                    aln_graph = &identity_path_graph;
                }
                
#ifdef debug_anchored_surject
                cerr << "made split, linearized path graph with " << aln_graph->get_node_count() << " nodes" << endl;
#endif
                
                std::function<pair<id_t, bool>(id_t)> projection_trans = [&](id_t node_id) {
                    handle_t handle = path_graph.get_underlying_handle(aln_graph->get_underlying_handle(aln_graph->get_handle(node_id)));
                    return pair<id_t, bool>(path_position_graph->get_id(handle), path_position_graph->get_is_reverse(handle));
                };
                
                // choose where we will get the sequence and path chunks from for the multipath alignment
                const vector<path_chunk_t>* mp_aln_path_chunks = &path_chunks;
                const Alignment* mp_aln_source = &source;
                vector<path_chunk_t> subset_path_chunks;
                Alignment interval_source;
                size_t interval_offset = 0; // the index of the interval of the read we will consider
                if (disjoint_increasing && get<2>(ref_path_interval).size() != path_chunks.size()) {
                    // we will only use a subset of the path chunks and an interval of the read
                    auto left = (interval_idx > 0) ? read_intervals[interval_idx - 1].second : source.sequence().begin();
                    auto right = (interval_idx + 1 < read_intervals.size()) ? read_intervals[interval_idx + 1].first : source.sequence().end();
                    left = min(left, read_intervals[interval_idx].first);
                    right = max(right, read_intervals[interval_idx].second);
#ifdef debug_anchored_surject
                    cerr << "assigning sequence to interval based on increasing order, giving read interval " << (left - source.sequence().begin()) << ":" << (right - source.sequence().begin()) << endl;
#endif
                    interval_offset = left - source.sequence().begin();
                    interval_source.set_sequence(string(left, right));
                    if (!source.quality().empty()) {
                        interval_source.set_quality(source.quality().substr(interval_offset, right - left));
                    }
                    for (auto i : get<2>(ref_path_interval)) {
                        const auto& path_chunk = path_chunks[i];
                        subset_path_chunks.emplace_back();
                        auto& subset_path_chunk = subset_path_chunks.back();
                        subset_path_chunk.first.first = interval_source.sequence().begin() + (path_chunk.first.first - left);
                        subset_path_chunk.first.second = interval_source.sequence().begin() + (path_chunk.first.second - left);
                        subset_path_chunk.second = path_chunk.second;
                    }
                    mp_aln_path_chunks = &subset_path_chunks;
                    mp_aln_source = &interval_source;
                }
                else if (get<2>(ref_path_interval).size() != path_chunks.size()) {
                    // we will only use a subset of the path chunks, but we can't clearly subdivide the read
#ifdef debug_anchored_surject
                    cerr << "not restricting sequence for interval due to non-increasing order" << endl;
#endif
                    subset_path_chunks.reserve(get<2>(ref_path_interval).size());
                    for (auto i : get<2>(ref_path_interval)) {
                        subset_path_chunks.emplace_back(path_chunks[i]);
                    }
                    mp_aln_path_chunks = &subset_path_chunks;
                }
#ifdef debug_anchored_surject
                if (!subset_path_chunks.empty()) {
                    cerr << "interval sequence of size " << mp_aln_source->sequence().size() << " contains a subset of path chunks:" << endl;
                    for (size_t i = 0; i < subset_path_chunks.size(); ++i) {
                        const auto& chunk = subset_path_chunks[i];
                        cerr << '\t' << i << ", interval source[" << (chunk.first.first - mp_aln_source->sequence().begin()) << ":" << (chunk.first.second - mp_aln_source->sequence().begin()) << "]: " << string(chunk.first.first, chunk.first.second) << endl;
                        cerr << "\t\t" << debug_string(chunk.second) << endl;
                        
                    }
                }
#endif
                auto normal_aligner = get_aligner(!source.quality().empty());
                // check whether it's necessary to do any alignment in this interval
                if (mp_aln_path_chunks->size() == 1 &&
                    mp_aln_path_chunks->front().first.first == mp_aln_source->sequence().begin() &&
                    mp_aln_path_chunks->front().first.second == mp_aln_source->sequence().end()) {
#ifdef debug_anchored_surject
                    cerr << "chunk constitutes full alignment of this interval, no need for multipath alignment" << endl;
#endif
                    to_proto_path(mp_aln_path_chunks->front().second, *surjected_aln.mutable_path());
                    surjected_aln.set_score(normal_aligner->scorer->score_contiguous_alignment(surjected_aln));
                    // TODO: it should be possible to rely on the ref chunks here rather than using the path scan later
                }
                else {
                    // we will need to use the multipath alignment
                        
                    // the interval that could be touched by an alignment
                    size_t subgraph_bases = ref_interval_end - ref_interval_begin;
                    if (mp_aln_source->sequence().size() > 0 && subgraph_bases / (double) mp_aln_source->sequence().size() > max_subgraph_bases_per_read_base &&
                        mp_aln_source->sequence().size() * subgraph_bases > min_absolute_align_size_to_refuse) {
#ifdef debug_always_warn_on_too_long
                        cerr << "gave up on too long read " + source.name() + "\n";
#endif
                        if (!warned_about_subgraph_size.test_and_set()) {
                            cerr << "warning[vg::Surjector]: Refusing to perform very large alignment against "
                                << subgraph_bases << " bp strand split subgraph for read " << source.name()
                                << " length " << source.sequence().size() << "; suppressing further warnings." << endl;
                        }
                        surjected_aln.set_sequence(source.sequence());
                        surjected_aln.set_quality(source.quality());
                        continue;
                    }
                    
                    // compute the connectivity between the path chunks
                    // TODO: i'm not sure if we actually need to preserve all indel anchors in either case, but i don't
                    // want to change too much about the anchoring logic at once while i'm switching from blanket preservation
                    // to a more targeted method
                    bool preserve_tail_indel_anchors = (sinks_are_anchors || sources_are_anchors);
                    MultipathAlignmentGraph mp_aln_graph(*aln_graph, *mp_aln_path_chunks, *mp_aln_source, projection_trans, !preserve_N_alignments,
                                                         preserve_tail_indel_anchors);
                    
#ifdef debug_anchored_surject
                    size_t total_edges = mp_aln_graph.count_reachability_edges();
                    cerr << "constructed reachability graph with " << total_edges << " edges" << endl;
#endif

                    // we don't overlap this reference path at all or we filtered out all of the path chunks, so just make a sentinel
                    if (mp_aln_graph.empty()) {
                        surjected_aln.set_sequence(source.sequence());
                        surjected_aln.set_quality(source.quality());
                        path_range_out.first = path_range_out.second = graph->path_end(path_handle);
#ifdef debug_anchored_surject
                        cerr << "multipath alignment graph is empty, returning sentinel" << endl;
#endif
                        continue;
                    }
                    
                    // TODO: is this necessary in a linear graph?
                    vector<size_t> topological_order;
                    mp_aln_graph.topological_sort(topological_order);
                    mp_aln_graph.remove_transitive_edges(topological_order);
                    
                    if (!sinks_are_anchors && !sources_are_anchors) {
                        // We are allowed to create new sources and sinks.
                        
                        // Drop material that looks implausible.
                        vector<size_t> scratch(topological_order.size());
                        mp_aln_graph.prune_to_high_scoring_paths(*mp_aln_source, get_aligner(!source.quality().empty()), 2.0, topological_order, scratch);
                    }
                    
#ifdef debug_anchored_surject
                    size_t after_prune_edges = mp_aln_graph.count_reachability_edges();
                    cerr << "pruning for high scoring paths leaves " << after_prune_edges << " edges after removing " << (total_edges - after_prune_edges) << endl;
                    total_edges = after_prune_edges;
#endif
                    
                    if (allow_negative_scores && mp_aln_graph.max_shift() > min_shift_for_prune) {
                        // we have at least one or more large implied indels, we will try to prune them away
                        // while maintaining topological invariants to save compute on low-promise alignments
                        mp_aln_graph.prune_high_shift_edges(shift_prune_diff, sources_are_anchors, sinks_are_anchors);
                        
    #ifdef debug_anchored_surject
                        size_t after_shift_edges = mp_aln_graph.count_reachability_edges();
                        cerr << "pruning for shift leaves " << after_shift_edges << " edges after removing " << (total_edges - after_shift_edges) << endl;
                        total_edges = after_shift_edges;
    #endif
                    }
                                    
                    // align the intervening segments and store the result in a multipath alignment
                    multipath_alignment_t mp_aln;
                    mp_aln_graph.align(*mp_aln_source, *aln_graph, normal_aligner, dp_aligner ? dp_aligner.get() : normal_aligner,
                                       false,                                    // anchors as matches
                                       1,                                        // max alt alns
                                       false,                                    // dynamic alt alns
                                       numeric_limits<int64_t>::max(),           // max gap
                                       0.0,                                      // pessimistic tail gap multiplier
                                       max_tail_length,                          // max length of tail to align
                                       false,                                    // simplify topologies
                                       0,                                        // unmergeable len
                                       choose_band_padding,                      // band padding
                                       mp_aln,                                   // output
                                       nullptr,                                  // snarl manager
                                       nullptr,                                  // distance index
                                       nullptr,                                  // projector
                                       allow_negative_scores,                    // subpath local
                                       rev_strand,                               // left/right align
                                       max_band_cells);                          // computation limit for banded global aligner
                    
                    topologically_order_subpaths(mp_aln);
                    
                    // identify the source subpaths (necessary for subpath-global optimal alignment algorithm)
                    identify_start_subpaths(mp_aln);
                    
                    if (preserve_tail_indel_anchors) {
                        // this code path sometimes produces subpaths that have no aligned bases, which
                        // sometimes play poorly with other parts of the code base
                        remove_empty_alignment_sections(mp_aln);
                    }
                    
                    for (size_t i = 0; i < mp_aln.subpath_size(); i++) {
                        // translate back into the original ID space
                        translate_oriented_node_ids(*mp_aln.mutable_subpath(i)->mutable_path(), projection_trans);
                    }
                    
#ifdef debug_anchored_surject
                    cerr << "made multipath alignment " << debug_string(mp_aln) << endl;
#endif
                    
#ifdef debug_validate_anchored_multipath_alignment
                    if (!validate_multipath_alignment(mp_aln, *graph)) {
                        cerr << "WARNING: multipath alignment for surjection of " << source.name() << " with sequence " << " failed to validate" << endl;
                    }
#endif
                    // concatenate the subpaths either locally or globally, depending on whether we're
                    // allowing negative scores
                    optimal_alignment(mp_aln, surjected_aln, allow_negative_scores);
                }
                
                surjected_aln.set_sequence(source.sequence());
                surjected_aln.set_quality(source.quality());
                
                if (mp_aln_source != &source && surjected_aln.path().mapping_size() != 0) {
                    // we need to add back in the sequence that we trimmed out for this interval
                    if (interval_offset != 0) {
                        auto mapping = surjected_aln.mutable_path()->mutable_mapping(0);
                        if (mapping->edit(0).from_length() == 0) {
                            // extend the soft-clip
                            auto edit = mapping->mutable_edit(0);
                            edit->set_sequence(source.sequence().substr(0, interval_offset) + edit->sequence());
                            edit->set_to_length(edit->sequence().size());
                        }
                        else {
                            // add a soft-clip to beginning
                            mapping->add_edit();
                            for (size_t i = mapping->edit_size() - 1; i > 0; --i) {
                                mapping->mutable_edit(i)->Swap(mapping->mutable_edit(i - 1));
                            }
                            auto edit = mapping->mutable_edit(0);
                            edit->set_from_length(0);
                            edit->set_to_length(interval_offset);
                            edit->set_sequence(source.sequence().substr(0, interval_offset));
                            // remove a false full length bonus
                            surjected_aln.set_score(surjected_aln.score() - normal_aligner->scorer->full_length_bonus);
                        }
                    }
                    if (interval_offset + mp_aln_source->sequence().size() < source.sequence().size()) {
                        auto path = surjected_aln.mutable_path();
                        auto mapping = path->mutable_mapping(path->mapping_size() - 1);
                        auto clip_seq = source.sequence().substr(interval_offset + mp_aln_source->sequence().size(), source.sequence().size());
                        auto edit = mapping->mutable_edit(mapping->edit_size() - 1);
                        if (edit->from_length() == 0) {
                            // extend the soft-clip
                            edit->set_sequence(edit->sequence() + clip_seq);
                            edit->set_to_length(edit->sequence().size());
                        }
                        else {
                            // add a soft-clip to the end
                            auto new_edit = mapping->add_edit();
                            new_edit->set_from_length(0);
                            new_edit->set_to_length(clip_seq.size());
                            new_edit->set_sequence(clip_seq);
                            // remove a false full length bonus
                            surjected_aln.set_score(surjected_aln.score() - normal_aligner->scorer->full_length_bonus);
                        }
                    }
#ifdef debug_anchored_surject
                    cerr << "added in soft-clips for trimmed supplementary sequence: " << pb2json(surjected_aln) << endl;
#endif
                }
                
                const auto& surj_path = surjected_aln.path();
                
                if (surj_path.mapping_size() > 0) {
                    // the surjection is mapped
                    
#ifdef debug_anchored_surject
                    cerr << "assigning a path range to surjected path: " << pb2json(surj_path) << endl;
#endif
                    size_t mappings_matched = 0;
                    
                    // look in either the forward or reverse orientation along the path
                    
#ifdef debug_anchored_surject
                    cerr << "looking for path range on " << (rev_strand ? "reverse" : "forward") << " strand, for " << surj_path.mapping_size() << " mappings" << endl;
#endif
                    
                    step_handle_t step = graph->get_step_at_position(path_handle, get<0>(ref_path_interval));
                    step_handle_t end = graph->get_next_step(graph->get_step_at_position(path_handle, get<1>(ref_path_interval)));
                    
                    // walk the identified interval
                    for (; step != end; step = graph->get_next_step(step)) {
                        size_t idx = rev_strand ? surj_path.mapping_size() - mappings_matched - 1 : mappings_matched;
                        const auto& pos = surj_path.mapping(idx).position();
                        handle_t handle = graph->get_handle_of_step(step);
                        if (graph->get_id(handle) == pos.node_id() &&
                            ((graph->get_is_reverse(handle) != pos.is_reverse()) == rev_strand)) {
                            // we found the next position we were expecting to
                            if (mappings_matched == 0 || rev_strand) {
                                path_range_out.first = step;
                            }
                            if (mappings_matched == 0 || !rev_strand) {
                                path_range_out.second = step;
                            }
                            ++mappings_matched;
#ifdef debug_anchored_surject
                            cerr << "\tmatch at node " << graph->get_id(handle) << " " << graph->get_is_reverse(handle) << " at position " << graph->get_position_of_step(step) << endl;
#endif
                            if (mappings_matched == surj_path.mapping_size()) {
#ifdef debug_anchored_surject
                                cerr << "\t\tcompleted a match" << endl;
#endif
                                if (!all_path_ranges_out) {
                                    // we are satisfied with one path range
                                    break;
                                }
                                else {
                                    // record it and reset the search
                                    all_path_ranges_out->back().push_back(path_range_out);
                                    // return as if you hadn't matched at the start of this potential match
                                    mappings_matched = 0;
                                    // and go back to where we started on the path
                                    // TODO: this is potentially quadratic, there are faster algorithms
                                    step = rev_strand ? path_range_out.second : path_range_out.first;
                                }
                            }
                        }
                        else {
                            // we mismatched the path
                            if (mappings_matched) {
                                // return as if you hadn't matched at the start of this potential match
                                mappings_matched = 0;
                                // and go back to where we started on the path
                                // TODO: this is potentially quadratic, there are faster algorithms
                                step = rev_strand ? path_range_out.second : path_range_out.first;
                            }
#ifdef debug_anchored_surject
                            cerr << "\tmismatch at node " << graph->get_id(handle) << " " << graph->get_is_reverse(handle) << " at position " << graph->get_position_of_step(step) << endl;
#endif
                        }
                    }
                    if (all_path_ranges_out) {
                        if (all_path_ranges_out->empty()) {
                            cerr << "error: couldn't identify a path range corresponding to surjected read " << source.name()
                                 << " because there are no path ranges on path " << graph->get_path_name(path_handle) << endl;
                            cerr << "Surjected read dump: " << pb2json(surjected_aln) << endl;
                            exit(1);
                        }
                        path_range_out = all_path_ranges_out->back().front();
                    }
                    else if (mappings_matched != surj_path.mapping_size()) {
                        cerr << "error: couldn't identify a path range corresponding to surjected read " << source.name()
                             << " because " << mappings_matched << "/" << surj_path.mapping_size() << " mappings were matched on path " << graph->get_path_name(path_handle) << endl;
                        cerr << "Surjected read dump: " << pb2json(surjected_aln) << endl;
                        exit(1);
                    }
#ifdef debug_anchored_surject
                    // TODO: dump out path_range_out
                    cerr << "identified path range between steps on " << graph->get_id(graph->get_handle_of_step(path_range_out.first)) << " " << graph->get_position_of_step(path_range_out.first) << ", " << graph->get_id(graph->get_handle_of_step(path_range_out.second)) << " " << graph->get_position_of_step(path_range_out.second) << '\n';
#endif
                }
                else {
                    // sentinel to indicate that surjection is unmapped
                    path_range_out.first = path_range_out.second = graph->path_end(path_handle);
                }
                
#ifdef debug_anchored_surject
                cerr << "concatenated and translated alignment " << pb2json(surjected_aln) << endl;
#endif
            }
        }
                
        // make sure we only return an unmapped read when necessary
        bool have_mapped = false;
        for (size_t i = 0; i < surjected.size() && !have_mapped; ++i) {
            have_mapped = (surjected[i].first.path().mapping_size() != 0);
        }
        if (have_mapped) {
            // get rid of unmapped
            size_t removed = 0;
            for (size_t i = 0; i < surjected.size(); ++i) {
                if (surjected[i].first.path().mapping_size() == 0) {
                    ++removed;
                }
                else if (removed) {
                    surjected[i - removed] = std::move(surjected[i]);
                    if (all_path_ranges_out) {
                        (*all_path_ranges_out)[i - removed] = std::move((*all_path_ranges_out)[i]);
                    }
                }
            }
            if (removed) {
                surjected.resize(surjected.size() - removed);
                if (all_path_ranges_out) {
                    all_path_ranges_out->resize(all_path_ranges_out->size() - removed);
                }
#ifdef debug_anchored_surject
                cerr << "removing " << removed << " supplementary intervals for failure to align, leaving " << surjected.size() << " intervals with alignments" << endl;
#endif
            }
        }
        else {
            // only keep one sentinel for unmapped
            surjected.resize(1);
            if (all_path_ranges_out) {
                all_path_ranges_out->resize(1);
            }
        }
        
        // transfer applicable metadata (including data that doesn't transit through multipath_alignment_t)
        for (auto& surj : surjected) {
            surj.first.set_name(source.name());
            surj.first.set_read_group(source.read_group());
            surj.first.set_sample_name(source.sample_name());
            surj.first.set_mapping_quality(source.mapping_quality());
            surj.first.set_is_secondary(source.is_secondary());
            if (source.has_fragment_next()) {
                *surj.first.mutable_fragment_next() = source.fragment_next();
            }
            if (source.has_fragment_prev()) {
                *surj.first.mutable_fragment_prev() = source.fragment_prev();
            }
            if (source.has_annotation()) {
                *surj.first.mutable_annotation() = source.annotation();
            }
        }

        if (left_align) {
            for (size_t i = 0; i < surjected.size(); ++i) {

                auto& surj = surjected[i];

                // remember how many nodes the alignment visits before left-alignment
                size_t num_mappings = surj.first.path().mapping_size();

                // do left alignment relative to the strand
                if (rev_strand) {
                    normalize_indel_adjustment(surj.first, false, *path_position_graph, sinks_are_anchors);
                }
                else {
                    normalize_indel_adjustment(surj.first, true, *path_position_graph, sources_are_anchors);
                }

                surj.first.set_score(get_aligner(!source.quality().empty())->scorer->score_contiguous_alignment(source));

                // pinch in the step ranges if left-aligning caused us to shift the alignment off of the first node
                for (size_t j = 0, n = num_mappings - surj.first.path().mapping_size(); j < n; ++j) {

                    if (rev_strand) {
                        surj.second.second = path_position_graph->get_next_step(surj.second.second);
                    }
                    else {
                        surj.second.first = path_position_graph->get_next_step(surj.second.first);
                    }
                    if (all_path_ranges_out) {
                        for (auto& path_range : (*all_path_ranges_out)[i]) {
                            if (rev_strand) {
                                path_range.second = path_position_graph->get_next_step(path_range.second);
                            }
                            else {
                                path_range.first = path_position_graph->get_next_step(path_range.first);
                            }
                        }
                    }
                }
            }
        }
        
        return surjected;
    }

    unordered_map<pair<path_handle_t, bool>, pair<vector<Surjector::path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>
    Surjector::extract_overlapping_paths(const PathPositionHandleGraph* graph,
                                         const multipath_alignment_t& source,
                                         const unordered_set<path_handle_t>& surjection_paths,
                                         unordered_map<pair<path_handle_t, bool>, vector<tuple<size_t, size_t, int32_t>>>& connections_out) const {
        
        unordered_map<pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>> to_return;
        
        // reverse the connection edges for easy backwards lookup
        vector<vector<pair<size_t, int32_t>>> rev_connections(source.subpath_size());
        
        // compute the start of the read interval that corresponds to each mapping
        vector<vector<int64_t>> mapping_to_lengths(source.subpath_size());
        for (int64_t i = 0; i < source.subpath_size(); ++i) {
            mapping_to_lengths[i].resize(source.subpath(i).path().mapping_size(), 0);
            for (const auto& connection : source.subpath(i).connection()) {
                rev_connections[connection.next()].emplace_back(i, connection.score());
            }
        }
        for (int64_t i = 0; i < source.subpath_size(); ++i) {
            const auto& subpath = source.subpath(i);
            const auto& path = subpath.path();
            auto& subpath_to_length = mapping_to_lengths[i];
            int64_t thru_length = subpath_to_length.front();
            for (size_t j = 0; j < path.mapping_size(); ++j) {
                thru_length += mapping_to_length(path.mapping(j));
                if (j + 1 < path.mapping_size()) {
                    subpath_to_length[j + 1] = thru_length;
                }
            }
            for (auto n : subpath.next()) {
                mapping_to_lengths[n][0] = thru_length;
            }
            for (auto c : subpath.connection()) {
                mapping_to_lengths[c.next()][0] = thru_length;
            }
        }
        
        // map from (path, strand, subpath idx) to indexes among path chunks that have outgoing connections
        unordered_map<tuple<path_handle_t, bool, size_t>, vector<size_t>> connection_sources;
                
        // the mappings (subpath, mapping, step) that have already been associated
        unordered_set<tuple<int64_t, int64_t, step_handle_t>> associated;
        for (int64_t i = 0; i < source.subpath_size(); ++i) {
            const auto& path = source.subpath(i).path();
            int64_t prefix_to_length = 0;
            for (int64_t j = 0; j < path.mapping_size(); ++j) {
                const auto& mapping = path.mapping(j);
                const auto& pos = mapping.position();
                handle_t handle = graph->get_handle(pos.node_id(), pos.is_reverse());
                graph->for_each_step_on_handle(handle, [&](const step_handle_t& step) {
                    
                    path_handle_t path_handle = graph->get_path_handle_of_step(step);
                    
                    if (!surjection_paths.count(path_handle) || associated.count(make_tuple(i, j, step))) {
                        // this is not on a path we're surjecting to, or we've already
                        // done it
                        return;
                    }
                    
#ifdef debug_multipath_surject
                    cerr << "starting new path DFS for subpath " << i << ", mapping " << j << ", path " << graph->get_path_name(path_handle) << ", step at " << graph->get_position_of_step(step) << endl;
#endif
                    
                    // do DFS starting from this mapping to find maximal path overlapping chunks
                    
                    // records of (subpath, mapping, next edge idx, step here)
                    // internal mappings are treated as having a single edge
                    vector<tuple<int64_t, int64_t, int64_t, step_handle_t>> stack;
                    stack.emplace_back(i, j, 0, step);
                    bool added_new_mappings = true;
                    while (!stack.empty()) {
                        
                        int64_t s_idx, m_idx, n_idx;
                        step_handle_t step_here;
                        tie(s_idx, m_idx, n_idx, step_here) = stack.back();
#ifdef debug_multipath_surject
                        cerr << "stack frame s " << s_idx << ", m " << m_idx << ", n " << n_idx << ", step at " << graph->get_position_of_step(step_here) << endl;
#endif
                        
                        const auto& subpath_here = source.subpath(s_idx);
                        const auto& path_here = subpath_here.path();
                        
                        if ((m_idx + 1 < path_here.mapping_size() && n_idx != 0)
                            || (m_idx + 1 == path_here.mapping_size() && (n_idx == subpath_here.next_size()
                                                                          || !subpath_here.connection().empty()))) {
                            // we've exhausted all of the outgoing adjacencies from this mapping
#ifdef debug_multipath_surject
                            cerr << "adjacencies exhausted or hit a connection" << endl;
#endif
                            if (added_new_mappings) {
                                
                                // a DFS traveresal has gone as far as possible, output the stack as a path
                                auto path_strand = make_pair(path_handle, handle != graph->get_handle_of_step(step));
                                auto& section_record = to_return[path_strand];
                                
                                if (m_idx + 1 == path_here.mapping_size() && !subpath_here.connection().empty()) {
                                    // record that connections leave this patch chunk
                                    connection_sources[make_tuple(path_handle, path_strand.second, s_idx)].push_back(section_record.first.size());
                                }
                                
                                // the interval of steps
                                section_record.second.emplace_back(get<3>(stack.front()), get<3>(stack.back()));
                                
                                section_record.first.emplace_back();
                                auto& chunk = section_record.first.back();
                                
                                // the aligned path
                                auto& path_chunk = chunk.second;
                                for (const auto& record : stack) {
                                    associated.emplace(get<0>(record), get<1>(record), get<3>(record));
                                    const auto& next_mapping = source.subpath(get<0>(record)).path().mapping(get<1>(record));
                                    const auto& next_pos = next_mapping.position();
                                    bool merged_mapping = false;
                                    if (path_chunk.mapping_size() != 0) {
                                        
                                        auto prev_mapping = path_chunk.mutable_mapping(path_chunk.mapping_size() - 1);
                                        const auto& prev_pos = prev_mapping->position();
                                        
                                        if (next_pos.node_id() == prev_pos.node_id() &&
                                            next_pos.is_reverse() == prev_pos.is_reverse() &&
                                            next_pos.offset() == prev_pos.offset() + mapping_from_length(*prev_mapping)) {
                                            // the next mapping is contiguous on a node with the previous one, we can merge
                                            // the two mappings into one
                                            
                                            auto prev_edit = prev_mapping->mutable_edit(prev_mapping->edit_size() - 1);
                                            const auto& next_edit = next_mapping.edit(0);
                                            if ((prev_edit->from_length() != 0) == (next_edit.from_length() != 0) &&
                                                (prev_edit->to_length() != 0) == (next_edit.to_length() != 0) &&
                                                prev_edit->sequence().empty() == next_edit.sequence().empty()) {
                                                
                                                prev_edit->set_from_length(prev_edit->from_length() + next_edit.from_length());
                                                prev_edit->set_to_length(prev_edit->to_length() + next_edit.to_length());
                                                prev_edit->set_sequence(prev_edit->sequence() + next_edit.sequence());
                                            }
                                            else {
                                                *prev_mapping->add_edit() = next_edit;
                                            }
                                            for (size_t k = 1; k < next_mapping.edit_size(); ++k) {
                                                *prev_mapping->add_edit() = next_mapping.edit(k);
                                            }
                                            
                                            merged_mapping = true;
                                        }
                                    }
                                    if (!merged_mapping) {
                                        // make a new mapping
                                        *path_chunk.add_mapping() = next_mapping;
                                    }
                                }
                                
                                if (j == 0) {
                                    // translate connections into the indexes of their path chunks
                                    // note: if these are on different strands, they'll be ignored
                                    for (const auto& c : rev_connections[i]) {
                                        for (auto source_idx : connection_sources[make_tuple(path_handle, path_strand.second, c.first)]) {
                                            
                                            // compute the distance along the path
                                            pos_t pos1 = final_position(section_record.first[source_idx].second);
                                            pos_t pos2 = initial_position(section_record.first.back().second);
                                            step_handle_t step1 = section_record.second[source_idx].second;
                                            step_handle_t step2 = section_record.second.back().first;
                                            int64_t dist;
                                            if (path_strand.second) {
                                                // reverse strand of path
                                                dist = (graph->get_position_of_step(step1)
                                                        + graph->get_length(graph->get_handle_of_step(step1))
                                                        - graph->get_position_of_step(step2)
                                                        - graph->get_length(graph->get_handle_of_step(step2))
                                                        + offset(pos2)
                                                        - offset(pos1));
                                            }
                                            else {
                                                // forward strand of path
                                                dist = (graph->get_position_of_step(step2)
                                                        - graph->get_position_of_step(step1)
                                                        + offset(pos2)
                                                        - offset(pos1));
                                            }
                                            
                                            if (dist >= 0) {
                                                connections_out[path_strand].emplace_back(source_idx, section_record.first.size() - 1,
                                                                                          c.second);
                                            }
                                        }
                                    }
                                }
                                
                                
                                // the read interval
                                chunk.first.first = source.sequence().begin() + mapping_to_lengths[i][j];
                                chunk.first.second = chunk.first.first + path_to_length(path_chunk);
                                
                                // remember that we've already emitted all the mappings currently on the stack
                                added_new_mappings = false;
#ifdef debug_multipath_surject
                                cerr << "converted stack into path " << debug_string(path_chunk) << endl;
                                cerr << "read interval is " << (chunk.first.first - source.sequence().begin()) << ":" << (chunk.first.second - source.sequence().begin()) << " " << string(chunk.first.first, chunk.first.second) << endl;
#endif
                            }
                            
                            stack.pop_back();
                            continue;
                        }
                        
                        // mark that we have used this adjacency up
                        ++get<2>(stack.back());
                        
                        // get the indexes of the next mapping
                        const auto& mapping_here = path_here.mapping(m_idx);
                        int64_t next_s_idx, next_m_idx;
                        const path_mapping_t* next_mapping;
                        if (m_idx + 1 == path_here.mapping_size()) {
                            // mapping is at a subpath boundary
                            if (n_idx == 0) {
                                // check whether we branch to different segments of the same path
                                unordered_map<path_handle_t, vector<step_handle_t>> next_steps;
                                for (auto n : subpath_here.next()) {
                                    const auto& path = source.subpath(n).path();
                                    // search through path until we find an aligned base
                                    size_t p_idx = 0;
                                    while (p_idx + 1 < path.mapping_size() && mapping_from_length(path.mapping(p_idx)) == 0) {
                                        ++p_idx;
                                    }
                                    const auto& pos = path.mapping(p_idx).position();
                                    handle_t h = graph->get_handle(pos.node_id(), pos.is_reverse());
                                    graph->for_each_step_on_handle(h, [&](const step_handle_t& step) {
                                        next_steps[graph->get_path_handle_of_step(step)].push_back(step);
                                    });
                                }
                                bool branches_along_path = false;
                                for (pair<const path_handle_t, vector<step_handle_t>>& path_steps : next_steps) {
                                    sort(path_steps.second.begin(), path_steps.second.end());
                                    if (unique(path_steps.second.begin(), path_steps.second.end()) - path_steps.second.begin() > 1) {
                                        // the next subpaths along this branch point reach different places on the same
                                        // path, we have to avoid this so that the splicing logic will work
                                        branches_along_path = true;
                                        break;
                                    }
                                }
                                
                                if (branches_along_path) {
#ifdef debug_multipath_surject
                                    cerr << "setting n to end to abort DFS to preserve a blunt end at a possible splice edge" << endl;
#endif
                                    // we'll prematurely end the DFS at this mapping
                                    get<2>(stack.back()) = subpath_here.next_size();
                                    continue;
                                }
                            }
                            next_s_idx = subpath_here.next(n_idx);
                            if (!rev_connections[next_s_idx].empty()) {
                                // we always break a path chunk at a connection
                                continue;
                            }
                            next_m_idx = 0;
                            next_mapping = &source.subpath(next_s_idx).path().mapping().front();
                        }
                        else {
                            // mapping is not at a subpath boundary
                            next_s_idx = s_idx;
                            next_m_idx = m_idx + 1;
                            next_mapping = &path_here.mapping(next_m_idx);
                        }
#ifdef debug_multipath_surject
                        cerr << "next s " << next_s_idx << ", m " << next_m_idx << endl;
#endif
                        
                        // check if the next position is consistent with the path we're walking
                        const auto& pos_here = mapping_here.position();
                        const auto& next_pos = next_mapping->position();
                        if (pos_here.node_id() == next_pos.node_id()
                            && pos_here.is_reverse() == next_pos.is_reverse()
                            && pos_here.offset() + mapping_from_length(mapping_here) == next_pos.offset()) {
                            // mappings are abutting within a node, don't leave the current step
                            stack.emplace_back(next_s_idx, next_m_idx, 0, step_here);
                            added_new_mappings = true;
                        }
                        else {
                            // mappings cross an edge in the graph
                            bool strand_rev = pos_here.is_reverse() != graph->get_is_reverse(graph->get_handle_of_step(step_here));
                            step_handle_t next_step = strand_rev ? graph->get_previous_step(step_here) : graph->get_next_step(step_here);
                            if (next_step != graph->path_end(path_handle) && next_step != graph->path_front_end(path_handle)) {
                                
                                handle_t next_handle = graph->get_handle_of_step(next_step);
                                if (graph->get_id(next_handle) == next_pos.node_id() &&
                                    (graph->get_is_reverse(next_handle) != next_pos.is_reverse()) == strand_rev) {
                                    // the next mapping is along the path how we would expect
#ifdef debug_multipath_surject
                                    cerr << "the next mapping is adjacent in the path" << endl;
#endif
                                    stack.emplace_back(next_s_idx, next_m_idx, 0, next_step);
                                    added_new_mappings = true;
                                }
#ifdef debug_multipath_surject
                                else {
                                    cerr << "the next mapping is not adjacent in the path" << endl;
                                }
#endif
                            }
#ifdef debug_multipath_surject
                            else {
                                cerr << "we have hit the end of the path" << endl;
                            }
#endif
                        }
                    }
                });
            }
        }
                
        return to_return;
    }
    
    unordered_map<pair<path_handle_t, bool>, pair<vector<Surjector::path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>
    Surjector::extract_overlapping_paths(const PathPositionHandleGraph* graph, const Alignment& source,
                                         const unordered_set<path_handle_t>& surjection_paths) const {
        
        unordered_map<pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>> to_return;
        
        const Path& path = source.path();
        
        // for each path that we're extending, the previous step and the strand we were at on it
        // mapped to the index of that path chunk in the path's vector
        // note: we also keep the path_handle_t instead of extracting it from the step because this operation
        // is slow on GBZ
        unordered_map<step_handle_t, pair<size_t, path_handle_t>> fwd_extending_steps, rev_extending_steps;
        int64_t through_to_length = 0;
        
        for (size_t i = 0; i < path.mapping_size(); i++) {
            
            int64_t before_to_length = through_to_length;
            through_to_length += mapping_to_length(path.mapping(i));
            
            const Position& pos = path.mapping(i).position();
            handle_t handle = graph->get_handle(pos.node_id(), pos.is_reverse());
            
#ifdef debug_anchored_surject
            cerr << "looking for paths on mapping " << i << " at position " << make_pos_t(pos) << endl;
#endif
            
            unordered_map<step_handle_t, pair<size_t, path_handle_t>> next_fwd_extending_steps, next_rev_extending_steps;
            
            for (const step_handle_t& step : graph->steps_of_handle(handle)) {
                
#ifdef debug_anchored_surject
                cerr << "found a step on " << graph->get_path_name(graph->get_path_handle_of_step(step)) << endl;
#endif
                
                path_handle_t path_handle = graph->get_path_handle_of_step(step);
                if (!surjection_paths.count(path_handle)) {
                    // we are not surjecting onto this path
#ifdef debug_anchored_surject
                    cerr << "not surjecting to this path, skipping" << endl;
#endif
                    continue;
                }
                
                // We always see paths on the forward strand, so we need to
                // work out if the read is running along the path in the path's
                // forward (false) or reverse (true) direction.
                //
                // If the read visits the node in a different orientation than
                // the path does, then the read runs along the path in reverse.
                bool path_strand = graph->get_is_reverse(handle) != graph->get_is_reverse(graph->get_handle_of_step(step));
                
#ifdef debug_anchored_surject
                cerr << "path strand is rev? " << path_strand << endl;
#endif
                
                auto& next_extending_steps = path_strand ? next_rev_extending_steps : next_fwd_extending_steps;
                
                next_extending_steps[step] = make_pair(numeric_limits<size_t>::max(), path_handle);
            }
            
            // TODO: forward and reverse code is repetitive
            
            // extend forward strand steps
            for (const auto& extending_step : fwd_extending_steps) {
                auto next_step = graph->get_next_step(extending_step.first);
                auto it = next_fwd_extending_steps.find(next_step);
                if (it != next_fwd_extending_steps.end()) {
                    it->second.first = extending_step.second.first;
                    auto& path_chunks = to_return[make_pair(it->second.second, false)];
                    auto& aln_chunk = path_chunks.first[extending_step.second.first];
                    auto& ref_chunk = path_chunks.second[extending_step.second.first];
                    
                    // extend the range of the path on the reference
                    ref_chunk.second = it->first;
                    // move the end of the sequence out
                    aln_chunk.first.second = source.sequence().begin() + through_to_length;
                    // add this mapping
                    from_proto_mapping(path.mapping(i), *aln_chunk.second.add_mapping());
                }
            }
            // initialize new chunks for steps that did not extend
            for (pair<const step_handle_t, pair<size_t, path_handle_t>>& extended_step : next_fwd_extending_steps) {
                if (extended_step.second.first == numeric_limits<size_t>::max()) {
                    
                    auto& path_chunks = to_return[make_pair(extended_step.second.second, false)];
                    
                    extended_step.second.first = path_chunks.first.size();
                    
                    path_chunks.first.emplace_back();
                    path_chunks.second.emplace_back();
                    auto& aln_chunk = path_chunks.first.back();
                    auto& ref_chunk = path_chunks.second.back();
                    // init the ref interval with the interval along the embedded path
                    ref_chunk.first = extended_step.first;
                    ref_chunk.second = extended_step.first;
                    // init the new chunk with the sequence interval
                    aln_chunk.first.first = source.sequence().begin() + before_to_length;
                    aln_chunk.first.second = source.sequence().begin() + through_to_length;
                    // and with the first mapping
                    from_proto_mapping(path.mapping(i), *aln_chunk.second.add_mapping());
                    
#ifdef debug_anchored_surject
                    cerr << "step on " << graph->get_id(graph->get_handle_of_step(extended_step.first)) << ", pos " << graph->get_position_of_step(extended_step.first) << " has no preceeding forward chunk, so start new chunk " << path_chunks.first.size() - 1 << endl;
#endif
                }
            }
            for (pair<const step_handle_t, pair<size_t, path_handle_t>>& extended_step : next_rev_extending_steps) {
                
                auto& path_chunks = to_return[make_pair(extended_step.second.second, true)];
                
                auto prev_step = graph->get_next_step(extended_step.first);
                auto it = rev_extending_steps.find(prev_step);
                if (it != rev_extending_steps.end()) {
                    extended_step.second.first = it->second.first;
                    auto& aln_chunk = path_chunks.first[extended_step.second.first];
                    auto& ref_chunk = path_chunks.second[extended_step.second.first];
                    
                    // extend the range of the path on the reference
                    ref_chunk.second = extended_step.first;
                    // move the end of the sequence out
                    aln_chunk.first.second = source.sequence().begin() + through_to_length;
                    // add this mapping
                    from_proto_mapping(path.mapping(i), *aln_chunk.second.add_mapping());
                }
                else {
                    extended_step.second.first = path_chunks.first.size();
                    
                    path_chunks.first.emplace_back();
                    path_chunks.second.emplace_back();
                    auto& aln_chunk = path_chunks.first.back();
                    auto& ref_chunk = path_chunks.second.back();
                    // init the ref interval with the interval along the embedded path
                    ref_chunk.first = extended_step.first;
                    ref_chunk.second = extended_step.first;
                    // init the new chunk with the sequence interval
                    aln_chunk.first.first = source.sequence().begin() + before_to_length;
                    aln_chunk.first.second = source.sequence().begin() + through_to_length;
                    // and with the first mapping
                    from_proto_mapping(path.mapping(i), *aln_chunk.second.add_mapping());
                    
#ifdef debug_anchored_surject
                    cerr << "step on " << graph->get_id(graph->get_handle_of_step(extended_step.first)) << ", pos " << graph->get_position_of_step(extended_step.first) << " has no preceeding reverse chunk, so start new chunk " << path_chunks.first.size() - 1 << endl;
#endif

                }
            }
            
            // we've finished extending the steps from the previous mapping, so we replace them
            // with the steps we found in this iteration that we want to extend on the next one
            fwd_extending_steps = std::move(next_fwd_extending_steps);
            rev_extending_steps = std::move(next_rev_extending_steps);
        }
        
        return to_return;
    }

    void Surjector::filter_redundant_path_chunks(bool path_rev, vector<path_chunk_t>& path_chunks,
                                                 vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                                 vector<tuple<size_t, size_t, int32_t>>& connections) const {
        
        
#ifdef debug_filter_paths
        cerr << "filtering redundant path chunks" << endl;
#endif
        
        assert(path_chunks.size() == ref_chunks.size());
        vector<size_t> order(path_chunks.size(), 0);
        for (size_t i = 1; i < order.size(); ++i) {
            order[i] = i;
        }
        
        // convert connections to adjacency lists
        vector<vector<pair<size_t, int32_t>>> inward_connections(path_chunks.size()), outward_connections(path_chunks.size());
        for (const auto& connection : connections) {
            inward_connections[get<1>(connection)].emplace_back(get<0>(connection), get<2>(connection));
            outward_connections[get<0>(connection)].emplace_back(get<1>(connection), get<2>(connection));
        }
        
        // sort the adjacency lists for easy determination of subsets
        for (auto& adj : inward_connections) {
            sort(adj.begin(), adj.end());
        }
        for (auto& adj : outward_connections) {
            sort(adj.begin(), adj.end());
        }
        
#ifdef debug_filter_paths
        cerr << "original order for chunks" << endl;
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            cerr << i << ": " << string(path_chunks[i].first.first, path_chunks[i].first.second) << " " << debug_string(path_chunks[i].second) << endl;
        }
        cerr << "connections" << endl;
        for (size_t i = 0; i < outward_connections.size(); ++i) {
            cerr << i << ":";
            for (const auto& c : outward_connections[i]) {
                cerr << " (" << c.first << " " << c.second << ")";
            }
            cerr << endl;
        }
#endif
        
        // test it one adjacency list entry is a subset of another (assumes sort)
        auto is_subset = [](const vector<pair<size_t, int32_t>>& sub, const vector<pair<size_t, int32_t>>& super) {
            size_t i = 0, j = 0;
            while (i < sub.size() && j < super.size()) {
                if (sub[i] == super[j]) {
                    ++i;
                    ++j;
                }
                else {
                    ++j;
                }
            }
            return (i == sub.size());
        };
        
        // order the path chunks by the left index of their read interval
        // and break ties in favor of longer intervals (so that the filteree
        // will come later in the vector as we expect)
        // among paths that are still tied, prioritize path chunks with more
        // connections
        stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
            auto& chunk1 = path_chunks[i];
            auto& chunk2 = path_chunks[j];
            return (chunk1.first.first < chunk2.first.first ||
                    (chunk1.first.first == chunk2.first.first && chunk1.first.second > chunk2.first.second) ||
                    (chunk1.first.first == chunk2.first.first && chunk1.first.second == chunk2.first.second &&
                     (inward_connections[i].size() + outward_connections[i].size()
                      > inward_connections[j].size() + outward_connections[j].size())));
        });
        
#ifdef debug_filter_paths
        cerr << "sort order for chunks" << endl;
        for (auto i : order) {
            cerr << i << ": " << string(path_chunks[i].first.first, path_chunks[i].first.second) << " " << debug_string(path_chunks[i].second) << endl;
        }
#endif
        
        vector<bool> redundant(path_chunks.size(), false);
        
        // a heap where the top always points to the leftmost end of a read interval
        auto cmp = [&](int64_t i, int64_t j) {
            return path_chunks[i].first.second > path_chunks[j].first.second;
        };
        vector<int64_t> curr_chunks;
        
        for (int64_t i = 0; i < order.size(); ++i) {
            auto& chunk_here = path_chunks[order[i]];
#ifdef debug_filter_paths
            cerr << "looking for overlapping chunks for " << order[i] << endl;
            cerr << string(chunk_here.first.first, chunk_here.first.second) << " " << debug_string(chunk_here.second) << endl;
#endif
            
            // remove items from the heap if they are outside the window of this read interval
            while (!curr_chunks.empty() && path_chunks[curr_chunks.front()].first.second <= chunk_here.first.first) {
                pop_heap(curr_chunks.begin(), curr_chunks.end(), cmp);
                curr_chunks.pop_back();
            }
            
            for (auto j : curr_chunks) {
                if (path_chunks[j].first.first > chunk_here.first.first ||
                    path_chunks[j].first.second < chunk_here.first.second) {
                    // doesn't contain the right read interval
                    continue;
                }
                // check that the reference interval is contained
                if (path_rev) {
                    if (graph->get_position_of_step(ref_chunks[order[i]].first) > graph->get_position_of_step(ref_chunks[j].first)
                        || graph->get_position_of_step(ref_chunks[order[i]].second) < graph->get_position_of_step(ref_chunks[j].second)) {
                        continue;
                    }
                }
                else {
                    if (graph->get_position_of_step(ref_chunks[order[i]].first) < graph->get_position_of_step(ref_chunks[j].first)
                        || graph->get_position_of_step(ref_chunks[order[i]].second) > graph->get_position_of_step(ref_chunks[j].second)) {
                        continue;
                    }
                }
                
                auto& chunk_over = path_chunks[j];
                auto remaining = chunk_here.first.first - chunk_over.first.first;
#ifdef debug_filter_paths
                cerr << "overlap candidate " << j << endl;
                cerr << string(chunk_over.first.first, chunk_over.first.second) << " " << debug_string(chunk_over.second) << endl;
                cerr << "at relative read offset " << remaining << endl;
#endif
                
                // walk the part of the overlapping path that comes before the path here
                int64_t m_over_idx = 0, e_over_idx = 0;
                while (m_over_idx < chunk_over.second.mapping_size()
                       && remaining >= chunk_over.second.mapping(m_over_idx).edit(e_over_idx).to_length()
                       && remaining > 0) {
                    
                    remaining -= chunk_over.second.mapping(m_over_idx).edit(e_over_idx).to_length();
                    
#ifdef debug_filter_paths
                    cerr << "walk down overlapper before match at " << m_over_idx << " " << e_over_idx << endl;
#endif
                    
                    ++e_over_idx;
                    if (e_over_idx == chunk_over.second.mapping(m_over_idx).edit_size()) {
                        ++m_over_idx;
                        e_over_idx = 0;
                    }
                }
                
                // we might need to walk another subpath of with to length of 0 to get to the start
                // of the short path
                while (m_over_idx < chunk_over.second.mapping_size()
                       && chunk_over.second.mapping(m_over_idx).edit(e_over_idx).to_length() == 0
                       && (chunk_over.second.mapping(m_over_idx).position().node_id()
                           != chunk_here.second.mapping(0).position().node_id())
                       && (chunk_over.second.mapping(m_over_idx).position().is_reverse()
                           != chunk_here.second.mapping(0).position().is_reverse())
                       && (chunk_over.second.mapping(m_over_idx).position().offset()
                           != chunk_here.second.mapping(0).position().offset())) {
#ifdef debug_filter_paths
                    cerr << "walking forward through a deletion to find match" << endl;
#endif
                    ++e_over_idx;
                    if (e_over_idx == chunk_over.second.mapping(m_over_idx).edit_size()) {
                        ++m_over_idx;
                        e_over_idx = 0;
                    }
                }
                
#ifdef debug_filter_paths
                cerr << "search for overlap begins at over idx " << m_over_idx << " " << e_over_idx << endl;
#endif
                
                // we'll only consider it to match the paths meet at a mapping boundary
                bool matches = (remaining == 0 && e_over_idx == 0
                                && m_over_idx < chunk_over.second.mapping_size());
                if (!matches) {
#ifdef debug_filter_paths
                    cerr << "shorter path not at an internal mapping boundary" << endl;
#endif
                    continue;
                }
                
                bool shares_start = m_over_idx == 0;
                
                // try to walk the part of the path where they overlap
                int64_t m_here_idx = 0, e_here_idx = 0;
                while (m_over_idx < chunk_over.second.mapping_size() &&
                       m_here_idx < chunk_here.second.mapping_size()) {
#ifdef debug_filter_paths
                    cerr << "looking for match at " << m_over_idx << " " << e_over_idx << ", " << m_here_idx << " " << e_here_idx << endl;
#endif
                    
                    if (e_here_idx == 0) {
                        const auto& pos_over = chunk_over.second.mapping(m_over_idx).position();
                        const auto& pos_here = chunk_here.second.mapping(m_here_idx).position();
                        if (pos_here.node_id() != pos_over.node_id()
                            || pos_here.is_reverse() != pos_over.is_reverse()
                            || pos_here.offset() != pos_over.offset()) {
#ifdef debug_filter_paths
                            cerr << "mappings not at the same position" << endl;
#endif
                            matches = false;
                            break;
                        }
                    }
                    const auto& edit_over = chunk_over.second.mapping(m_over_idx).edit(e_over_idx);
                    const auto& edit_here = chunk_here.second.mapping(m_here_idx).edit(e_here_idx);
                    if (edit_here.from_length() != edit_over.from_length()
                        || edit_here.to_length() != edit_here.to_length()) {
                        // note: we don't need to worry about edit sequence because we know we're at
                        // the same read interval
                        
                        // the edits don't match
#ifdef debug_filter_paths
                        cerr << "edits don't match" << endl;
#endif
                        matches = false;
                        break;
                    }
                    
                    ++e_over_idx;
                    ++e_here_idx;
                    if (e_over_idx == chunk_over.second.mapping(m_over_idx).edit_size()) {
                        if (e_here_idx != chunk_here.second.mapping(m_here_idx).edit_size()) {
#ifdef debug_filter_paths
                            cerr << "mapping boundaries don't occur at the same place" << endl;
#endif
                            matches = false;
                            break;
                        }
                        ++m_over_idx;
                        e_over_idx = 0;
                    }
                    if (e_here_idx == chunk_here.second.mapping(m_here_idx).edit_size()) {
                        ++m_here_idx;
                        e_here_idx = 0;
                    }
                }
                
                                
                if (matches && m_here_idx == chunk_here.second.mapping_size()) {
                    
                    if (shares_start) {
#ifdef debug_filter_paths
                        cerr << "checking shared inward connections" << endl;
#endif
                        if (!is_subset(inward_connections[order[i]], inward_connections[j])) {
#ifdef debug_filter_paths
                            cerr << "connections are non-redundant" << endl;
#endif
                            // the chunk has unique inward connections, we can't eliminate it
                            continue;
                        }
                    }
                    else if (!inward_connections[order[i]].empty()) {
#ifdef debug_filter_paths
                        cerr << "has internal inward connections" << endl;
#endif
                        // has inward connections to the interior of the chunk
                        continue;
                    }
                    if (m_over_idx == chunk_over.second.mapping_size()) {
#ifdef debug_filter_paths
                        cerr << "checking shared outward connections" << endl;
#endif
                        if (!is_subset(outward_connections[order[i]], outward_connections[j])) {
#ifdef debug_filter_paths
                            cerr << "connections are non-redundant" << endl;
#endif
                            // the chunk has unique outward connections, we can't eliminate it
                            continue;
                        }
                    }
                    else if (!outward_connections[order[i]].empty()) {
#ifdef debug_filter_paths
                        cerr << "has internal outward connections" << endl;
#endif
                        // has outward connections to the interior of the chunk
                        continue;
                    }
                    
                    // the whole path matches an earlier, longer path
                    redundant[order[i]] = true;
#ifdef debug_filter_paths
                    cerr << "marking path chunk " << order[i] << " redundant" << endl;
#endif
                    break;
                }
            }
            
            // we only need to look at nonredundant chunks on later iterations
            if (!redundant[order[i]]) {
                curr_chunks.push_back(order[i]);
                push_heap(curr_chunks.begin(), curr_chunks.end());
            }
        }
        
        // filter down to nonredundant paths
        vector<size_t> removed_before(path_chunks.size() + 1, 0);
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            if (redundant[i]) {
#ifdef debug_filter_paths
                cerr << "filtering path chunk " << i << ": " << string(path_chunks[i].first.first, path_chunks[i].first.second) << " " << debug_string(path_chunks[i].second) << endl;
#endif
                ++removed_before[i];
            }
            else if (removed_before[i]) {
                path_chunks[i - removed_before[i]] = std::move(path_chunks[i]);
                ref_chunks[i - removed_before[i]] = std::move(ref_chunks[i]);
            }
            removed_before[i + 1] = removed_before[i];
        }
        if (removed_before.back() != 0) {
            path_chunks.resize(path_chunks.size() - removed_before.back());
            ref_chunks.resize(ref_chunks.size() - removed_before.back());
        }
        
        // update the indexes on connections and remove redundant ones
        size_t removed_so_far = 0;
        for (size_t i = 0; i < connections.size(); ++i) {
            auto& connection = connections[i];
            if (redundant[get<0>(connection)] || redundant[get<1>(connection)]) {
                ++removed_so_far;
            }
            else {
#ifdef debug_filter_paths
                cerr << "updating connection " << get<0>(connection) << " -> " << get<1>(connection) << endl;
#endif
                get<0>(connection) -= removed_before[get<0>(connection)];
                get<1>(connection) -= removed_before[get<1>(connection)];
                if (removed_so_far) {
                    connections[i - removed_so_far] = std::move(connection);
                }
            }
        }
        if (removed_so_far) {
            connections.resize(connections.size() - removed_so_far);
        }
        
        // sort the path chunks in lexicographic order like the downstream code expects
        
        if (!is_sorted(path_chunks.begin(), path_chunks.end(),
                       [&](path_chunk_t& a, path_chunk_t& b) { return a.first < b.first; })) {
            
#ifdef debug_filter_paths
            cerr << "putting path chunks in lexicographic order" << endl;
#endif
            
            // compute which index the chunks should end up in
            for (size_t i = 0; i < path_chunks.size(); ++i) {
                order[i] = i;
            }
            order.resize(path_chunks.size());
            stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
                return path_chunks[i].first < path_chunks[j].first;
            });
            vector<size_t> index(order.size());
            for (size_t i = 0; i < order.size(); ++i) {
                index[order[i]] = i;
            }
            
            // update the indexes of the connections
            for (auto& connection : connections) {
                get<0>(connection) = index[get<0>(connection)];
                get<1>(connection) = index[get<1>(connection)];
            }
            
            // and co-sort the vectors into the computed indexes
            for (size_t i = 0; i < index.size(); ++i) {
                while (index[i] != i) {
                    std::swap(path_chunks[i], path_chunks[index[i]]);
                    std::swap(ref_chunks[i], ref_chunks[index[i]]);
                    std::swap(index[i], index[index[i]]);
                }
            }
        }
    }

    bool Surjector::anchor_has_nearby_repeat(
        const string& sequence, const path_chunk_t& chunk,
        const pair<step_handle_t, step_handle_t>& step_range) const {

        if (max_slide <= 0) {
            return false;
        }

        // Limit the search radius to max_slide or twice the anchor span.
        auto slide_limit = [&](size_t span) {
            size_t limit = max_slide;
            return span > limit / 2 ? limit : span * 2;
        };
        // Find another exact occurrence within radius bases of the original start,
        // searching both directions and requiring the full occurrence to fit.
        auto has_repeat = [&](const string& bases, size_t start,
                              size_t span, size_t radius) {
            crash_unless(start <= bases.size());
            crash_unless(span <= bases.size() - start);
            if (span == 0 || radius == 0) {
                return false;
            }
            size_t left = min(radius, start);
            size_t right = min(radius, bases.size() - start - span);
            auto anchor_begin = bases.begin() + start;
            auto anchor_end = anchor_begin + span;
            for (size_t offset = start - left; offset <= start + right; ++offset) {
                if (offset != start && std::equal(anchor_begin, anchor_end,
                                                 bases.begin() + offset)) {
                    return true;
                }
            }
            return false;
        };

        // Search for another occurrence of the anchor's read sequence nearby.
        size_t read_start = chunk.first.first - sequence.begin();
        size_t read_span = chunk.first.second - chunk.first.first;
        if (has_repeat(sequence, read_start, read_span, slide_limit(read_span))) {
            return true;
        }

        // If no repeat found in the read, check the reference sequence covered by the anchor.
        size_t ref_span = path_from_length(chunk.second);
        size_t radius = slide_limit(ref_span);
        if (ref_span == 0 || radius == 0) {
            return false;
        }
        auto first_step = step_range.first;
        auto first_handle = graph->get_handle_of_step(first_step);
        auto path_handle = graph->get_path_handle_of_step(first_step);
        const auto& first_pos = chunk.second.mapping(0).position();
        bool reverse_relative_to_path =
            first_pos.is_reverse() != graph->get_is_reverse(first_handle);
        size_t step_start = graph->get_position_of_step(first_step);
        size_t node_length = graph->get_length(first_handle);
        size_t path_length = graph->get_path_length(path_handle);
        size_t mapping_offset = first_pos.offset();
        crash_unless(mapping_offset <= node_length);
        // TODO: What if the anchor crosses the origin of a circular path? Chunks
        // are extended with get_next_step(), which wraps there, so the anchor's
        // span can run past the path end and the checks below would crash.

        size_t anchor_start;
        if (reverse_relative_to_path) {
            size_t anchor_end = step_start + node_length - mapping_offset;
            crash_unless(ref_span <= anchor_end);
            anchor_start = anchor_end - ref_span;
        } else {
            anchor_start = step_start + mapping_offset;
        }
        crash_unless(anchor_start <= path_length);
        crash_unless(ref_span <= path_length - anchor_start);
        size_t left = min(radius, anchor_start);
        size_t right = min(radius, path_length - anchor_start - ref_span);
        size_t window_start = anchor_start - left;
        size_t window_length = left + ref_span + right;

        // Extract the entire search window once, in forward path order.
        string window;
        window.reserve(window_length);
        auto step = graph->get_step_at_position(path_handle, window_start);
        size_t within_step = window_start - graph->get_position_of_step(step);
        while (window.size() < window_length) {
            // get_handle_of_step() is oriented as the path traverses this step.
            auto handle = graph->get_handle_of_step(step);
            string node_sequence = graph->get_sequence(handle);
            size_t take = min(node_sequence.size() - within_step,
                              window_length - window.size());
            window.append(node_sequence, within_step, take);
            within_step = 0;
            if (window.size() < window_length) {
                crash_unless(graph->has_next_step(step));
                step = graph->get_next_step(step);
            }
        }
        return has_repeat(window, left, ref_span, radius);
    }

    void Surjector::prune_and_trim_anchors(const string& sequence, vector<path_chunk_t>& path_chunks,
                                           vector<pair<step_handle_t, step_handle_t>>& step_ranges,
                                           size_t left_tail_length, size_t right_tail_length) const {

        crash_unless(path_chunks.size() == step_ranges.size());

        if (!prune_suspicious_anchors && !prune_tail_region_anchors && max_anchors > path_chunks.size()) {
            // the settings don't require us to prune anything here
            return;
        }
        
        // Compute the lengths of all anchors
        std::vector<size_t> anchor_lengths;
        anchor_lengths.reserve(path_chunks.size());
        for (auto& chunk : path_chunks) {
            anchor_lengths.push_back(path_from_length(chunk.second));
        }
        
        // find the order we'll consider them for removal in
        vector<size_t> anchor_keep_order;
        if (max_anchors < numeric_limits<size_t>::max()) {
            anchor_keep_order = std::move(sort_permutation(anchor_lengths.begin(), anchor_lengths.end(), [&](const size_t& a, const size_t& b) {
                // Return true if the anchor with length a has to come first because it is longer.
                return a > b;
            }));
        }
        else {
            anchor_keep_order = std::move(range_vector(path_chunks.size()));
        }
        
        vector<bool> keep(path_chunks.size(), true);

        // Clamp tail lengths to the read length
        size_t read_length = sequence.size();
        left_tail_length = std::min(left_tail_length, read_length);
        right_tail_length = std::min(right_tail_length, read_length);
        size_t right_tail_begin = read_length - right_tail_length;

        if (prune_tail_region_anchors) {
            // Drop anchors whose entire read interval lies inside a mapper-declared tail region.
            for (int i = 0; i < path_chunks.size(); ++i) {
                auto& chunk = path_chunks[i];
                size_t anchor_read_start = chunk.first.first - sequence.begin();
                size_t anchor_read_end = chunk.first.second - sequence.begin();

                bool fully_in_left_tail = (left_tail_length > 0 && anchor_read_end <= left_tail_length);
                bool fully_in_right_tail = (right_tail_length > 0 && anchor_read_start >= right_tail_begin);

                if (fully_in_left_tail || fully_in_right_tail) {
#ifdef debug_anchored_surject
                    cerr << "anchor " << i << " (read[" << anchor_read_start << ":" << anchor_read_end
                        << "]) pruned for lying fully inside "
                        << (fully_in_left_tail ? "left" : "right")
                        << " tail region"
                        << " (left_tail_length=" << left_tail_length
                        << ", right_tail_length=" << right_tail_length << ")" << endl;
#endif
                    keep[i] = false;
                }
            }
        }

        if (prune_suspicious_anchors) {
#ifdef debug_anchored_surject
            cerr << "pruning suspicious anchors";
            if (!step_ranges.empty()) {
                cerr << " on path " << graph->get_path_name(graph->get_path_handle_of_step(step_ranges.front().first));
            }
            cerr << endl;
#endif
            for (int i = 0; i < path_chunks.size(); ++i) {
                auto& chunk = path_chunks[i];
                // Mark anchors that are themselves suspicious as not to be kept.

                if (!keep[i]) {
                    // Already pruned by the tail-region check above; skip remaining checks.
                    continue;
                }

                // Short tails
                if ((chunk.first.first == path_chunks.front().first.first || chunk.first.second == path_chunks.back().first.second) // Is at either tail
                    && (anchor_lengths[i] <= max_tail_anchor_prune || chunk.first.second - chunk.first.first <= max_tail_anchor_prune)) { // And is too short
#ifdef debug_anchored_surject
                    cerr << "anchor " << i << " (read interval " << (chunk.first.first - sequence.begin()) << " : " << (chunk.first.second - sequence.begin()) << ") pruned for being a short tail" << endl;
#endif
                    // this is a short anchor on one of the tails
                    keep[i] = false;
                    continue;
                }

                if (anchor_has_nearby_repeat(sequence, chunk, step_ranges[i])) {
#ifdef debug_anchored_surject
                    cerr << "anchor " << i
                         << " pruned for a nearby read or target-path repeat" << endl;
#endif
                    keep[i] = false;
                    continue;
                }

                // Low statistical complexity
                if ((anchor_lengths[i] <= max_low_complexity_anchor_prune || chunk.first.second - chunk.first.first <= max_low_complexity_anchor_prune)) {
                    SeqComplexity<6> chunk_complexity(chunk.first.first, chunk.first.second);
                    if (chunk.first.second - chunk.first.first < pad_suspicious_anchors_to_length) {
                        // We need to fetch out a sequence at least pad_suspicious_anchors_to_length bp long (unless the whole sequence is shorter) and analyze that.
                        
                        // There's no way to symmetrically (and thus
                        // independently of orientation) get an even-length
                        // window around an odd-length window, or visa versa.
                        // So express everything as per-side padding, and round it up.
                        size_t chunk_length = chunk.first.second - chunk.first.first;
                        size_t padding_per_side = (pad_suspicious_anchors_to_length - chunk_length + 1) / 2;

                        // Pad separately on each side to avoid read bounds
                        size_t left_padding = padding_per_side;
                        size_t right_padding = padding_per_side;

                        // Shift the padded window right if we hit the start
                        size_t start_offset = chunk.first.first - sequence.begin();
                        if (start_offset < left_padding) {
                            right_padding += (left_padding - start_offset);
                            left_padding = start_offset;
                        }

                        // Shift the padded window left if we hit the end
                        size_t remaining_until_end = sequence.end() - chunk.first.second;
                        if (remaining_until_end < right_padding) {
                            left_padding += (right_padding - remaining_until_end);
                            right_padding = remaining_until_end;
                        }

                        // If we hit the start again, clip since the whole window doesn't fit.
                        left_padding = min(left_padding, start_offset);

                        // TODO: Is there a more closed-form way to budge the padding?

                        // Now expand the iterator range without ever constructing pre-begin iterators
                        auto read_context_begin = chunk.first.first - left_padding;
                        auto read_context_end = chunk.first.second + right_padding;

                        SeqComplexity<6> context_complexity(read_context_begin, read_context_end);
                        // TODO: repetitive
                        for (int order = 1, max_order = 6; order <= max_order; ++order) {
#ifdef debug_anchored_surject
                            cerr << "padded anchor " << i << " (read[" << (chunk.first.first - sequence.begin()) << ":" << (chunk.first.second - sequence.begin()) << "]), seq " << string(read_context_begin, read_context_end) << ", order " << order << " with p-value " << context_complexity.p_value(order) << ", repetitive fraction " << chunk_complexity.repetitiveness(order) << endl;
#endif
                            if (context_complexity.p_value(order) < low_complexity_p_value) {
#ifdef debug_anchored_surject
                                cerr << "anchor " << i << " (read[" << (chunk.first.first - sequence.begin()) << ":" << (chunk.first.second - sequence.begin()) << "]) pruned for having context with low complexity at order " << order << ", p-value " << context_complexity.p_value(order) << " and anchor repetitive fraction " << chunk_complexity.repetitiveness(order) << endl;
#endif
                                // the sequences is repetitive at this order
                                keep[i] = false;
                                break;
                            }
                        }
                    }
                    else {
                        for (int order = 1; order <= 6; ++order) {
#ifdef debug_anchored_surject
                            cerr << "unpadded anchor " << i << " (read[" << (chunk.first.first - sequence.begin()) << ":" << (chunk.first.second - sequence.begin()) << "]), order " << order << ", p-value " << chunk_complexity.p_value(order) << ", repetitive fraction " << chunk_complexity.repetitiveness(order) << endl;
#endif
                            if (chunk_complexity.p_value(order) < low_complexity_p_value) {
#ifdef debug_anchored_surject
                                cerr << "anchor " << i << " (read[" << (chunk.first.first - sequence.begin()) << ":" << (chunk.first.second - sequence.begin()) << "]) pruned for being low complexity at order " << order << " with p-value " << chunk_complexity.p_value(order) << " and repetitive fraction " << chunk_complexity.repetitiveness(order) << endl;
#endif
                                // the sequences is repetitive at this order
                                keep[i] = false;
                                break;
                            }
                        }
                    }
                }
            }
        }
        
        size_t kept_anchors = 0;
        for (auto& i : anchor_keep_order) {
            // For each anchor longest to shortest
            if (kept_anchors < max_anchors) {
                // If we can keep it
                if (keep[i]) {
                    // And we want to keep it
                    // Remember we kept one
                    kept_anchors++;
                }
            } else {
                // After we keep enough, all other anchors can't be kept.
#ifdef debug_anchored_surject
                cerr << "anchor " << i << " pruned because we already have " << max_anchors << " anchors" << endl;
#endif
                keep[i] = false;
            }
        }
        
        // make sure we didn't flag all of the anchors for removal
        // TODO: What if all anchors are in the declared tails? This keeps one
        // anyway, so a path that only a tail maps to still gets a surjection.
        if (kept_anchors == 0) {
            // we filtered out all of the anchors, choose the longest one to keep
            // even though it failed the filter
            auto max_idx = anchor_keep_order.at(0);
#ifdef debug_anchored_surject
            cerr << "reversing decision to prune " << max_idx << endl;
#endif
            keep[max_idx] = true;
        }
        // we're keeping at least one anchor, so we should be able to throw away the other ones
        int removed_so_far = 0;
        for (int i = 0; i < path_chunks.size(); ++i) {
            if (!keep[i]) {
                ++removed_so_far;
            }
            else if (removed_so_far) {
                path_chunks[i - removed_so_far] = std::move(path_chunks[i]);
                step_ranges[i - removed_so_far] = std::move(step_ranges[i]);
            }
        }
        if (removed_so_far) {
            path_chunks.resize(path_chunks.size() - removed_so_far);
            step_ranges.resize(step_ranges.size() - removed_so_far);
        }
        
        if (prune_suspicious_anchors) {
            // also try to trim back anchors that have internal indels next to low complexity sequence
            
            for (size_t i = 0; i < path_chunks.size(); ++i) {
                
                auto& path_chunk = path_chunks[i];
                auto& ref_chunk = step_ranges[i];
                
                for (bool left_end : {true, false}) {
                    
                    // find the nearest indel to this end
                    int64_t incr = left_end ? 1 : -1;
                    size_t walked_to_length = 0;
                    size_t walked_from_length = 0;
                    size_t mapping_idx;
                    size_t edit_idx;
                    bool found_indel = false;
                    bool exited_indel = false;
                    // note: relying on underflow for the break conditions in the reverse direction
                    for (mapping_idx = left_end ? 0 : path_chunk.second.mapping_size() - 1;
                         (mapping_idx < path_chunk.second.mapping_size() &&
                          (walked_to_length < max_low_complexity_anchor_trim || walked_from_length < max_low_complexity_anchor_trim || found_indel));
                         mapping_idx += incr) {
                        
                        const auto& mapping = path_chunk.second.mapping(mapping_idx);
                        for (edit_idx = left_end ? 0 : mapping.edit_size() - 1;
                             (edit_idx < mapping.edit_size() &&
                              (walked_to_length < max_low_complexity_anchor_trim || walked_from_length < max_low_complexity_anchor_trim || found_indel));
                             edit_idx += incr) {
                            
                            const auto& edit = mapping.edit(edit_idx);
                            if (edit.from_length() == 0 || edit.to_length() == 0) {
                                found_indel = true;
                            }
                            else if (found_indel) {
                                exited_indel = true;
                                break;
                            }
                            walked_to_length += edit.to_length();
                            walked_from_length += edit.from_length();
                        }
                        if (exited_indel) {
                            break;
                        }
                    }
                    
                    if (found_indel && (walked_to_length < max_low_complexity_anchor_trim || walked_from_length < max_low_complexity_anchor_trim)) {
#ifdef debug_anchored_surject
                        cerr << "anchor " << i << " at read pos " << (path_chunk.first.first - sequence.begin()) << " has indel ending at at mapping " << mapping_idx << ", edit " << edit_idx << ", walked to length " << walked_to_length << ", walked from length " << walked_from_length << ", which is within " << max_low_complexity_anchor_trim << " of the " << (left_end ? "left" : "right") << " end of the anchor" << endl;
#endif
                        
                        // we found an indel in the anchor, now we test whether it's in a low complexity sequence
                        
                        auto trim_begin = left_end ? path_chunk.first.first : path_chunk.first.second - walked_to_length;
                        auto trim_end = left_end ? path_chunk.first.first + walked_to_length : path_chunk.first.second;
                        if (trim_begin == path_chunk.first.first && trim_end == path_chunk.first.second) {
                            // don't trim the entire anchor
#ifdef debug_anchored_surject
                            cerr << "trimming would eliminate the entire anchor, skipping trim from this end" << endl;
#endif
                            continue;
                        }
                        if (trim_end - trim_begin < pad_suspicious_anchors_to_length) {
                            // we need to get some extra sequence to have power to detect STRs
                            if (left_end) {
                                trim_begin = std::max(sequence.begin(), trim_end - pad_suspicious_anchors_to_length);
                            }
                            else {
                                trim_end = std::min(sequence.end(), trim_begin + pad_suspicious_anchors_to_length);
                            }
                        }
                        
                        // is the entire tail of this anchor low complexity?
                        SeqComplexity<6> trim_candidate_complexity(trim_begin, trim_end);
                        bool do_trim = false;
                        for (int order = 1; order <= 6 && !do_trim; ++order) {
                            if (trim_candidate_complexity.p_value(order) < low_complexity_p_value) {
#ifdef debug_anchored_surject
                                cerr << "anchor read sequence is low complexity with order " << order << " and p-value " << trim_candidate_complexity.p_value(order) << endl;
#endif
                                do_trim = true;
                            }
                        }
                        
                        if (!do_trim) {
                            // also try to find low complexity in the graph sequence
                            
                            // pull the ref sequence
                            std::string ref_seq;
                            bool path_rev = (graph->get_is_reverse(graph->get_handle_of_step(ref_chunk.first))
                                             != path_chunk.second.mapping().front().position().is_reverse());
                            
                            // get the left-most step to iterate along
                            step_handle_t step;
                            if (left_end) {
                                step = ref_chunk.first;
                            }
                            else {
                                step = ref_chunk.second;
                                size_t to_walk = path_chunk.second.mapping_size() - (mapping_idx + 1);
                                if (path_rev) {
                                    for (size_t j = 0; j < to_walk; ++j) {
                                        step = graph->get_next_step(step);
                                    }
                                }
                                else {
                                    for (size_t j = 0; j < to_walk; ++j) {
                                        step = graph->get_previous_step(step);
                                    }
                                }
                            }
                            
#ifdef debug_anchored_surject
                            cerr << "extracting reference sequence starting on node " << graph->get_id(graph->get_handle_of_step(step)) << (graph->get_is_reverse(graph->get_handle_of_step(step)) ? "-" : "+") << " at position " << graph->get_position_of_step(step) << endl;
#endif
                            
                            for (size_t m = left_end ? 0 : mapping_idx, n = left_end ? mapping_idx + 1 : path_chunk.second.mapping_size(); m < n; ++m) {
                                const auto& mapping = path_chunk.second.mapping(m);
                                size_t walked_from_length = 0;
                                for (size_t e = (!left_end && m == mapping_idx) ? edit_idx + 1 : 0,
                                     k = (left_end && m == mapping_idx) ? edit_idx : mapping.edit_size(); e < k; ++e) {
                                    walked_from_length += mapping.edit(e).from_length();
                                }
                                handle_t handle = graph->get_handle_of_step(step);
                                if (path_rev) {
                                    handle = graph->flip(handle);
                                }
                                size_t offset = mapping.position().offset();
                                if (!left_end && m == mapping_idx) {
                                    for (size_t e = 0; e <= edit_idx; ++e) {
                                        offset += mapping.edit(e).from_length();
                                    }
                                }
                                ref_seq.append(graph->get_subsequence(handle, offset, walked_from_length));
                                step = path_rev ? graph->get_previous_step(step) : graph->get_next_step(step);
                            }
                            
#ifdef debug_anchored_surject
                            cerr << "got reference sequence " << ref_seq << endl;
#endif
                            
                            if (ref_seq.size() < pad_suspicious_anchors_to_length) {
                                // we need to pad with additional sequence to have sufficient power to detect STRs
                                if (left_end) {
                                    step_handle_t step = ref_chunk.first;
                                    path_handle_t path = graph->get_path_handle_of_step(step);
                                    size_t prev_walked = 0;
                                    size_t walked = std::min<size_t>(pad_suspicious_anchors_to_length - ref_seq.size(),
                                                                     path_chunk.second.mapping().front().position().offset());
                                    while (walked < pad_suspicious_anchors_to_length - ref_seq.size()) {
                                        step = path_rev ? graph->get_next_step(step) : graph->get_previous_step(step);
                                        if (step == graph->path_end(path) || step == graph->path_front_end(path)) {
                                            step = path_rev ? graph->get_previous_step(step) : graph->get_next_step(step);
                                            break;
                                        }
                                        prev_walked = walked;
                                        walked += std::min<size_t>(pad_suspicious_anchors_to_length - ref_seq.size() - walked,
                                                                   graph->get_length(graph->get_handle_of_step(step)));
                                    }
                                    
                                    std::string padded_seq;
                                    if (step == ref_chunk.first) {
                                        size_t offset = path_chunk.second.mapping().front().position().offset();
                                        handle_t handle = graph->get_handle_of_step(step);
                                        if (path_rev) {
                                            handle = graph->flip(handle);
                                        }
                                        padded_seq = std::move(graph->get_subsequence(handle, offset - walked, walked));
                                    }
                                    else {
                                        size_t offset = graph->get_length(graph->get_handle_of_step(step)) - (walked - prev_walked);
                                        while (true) {
                                            handle_t handle = graph->get_handle_of_step(step);
                                            if (path_rev) {
                                                handle = graph->flip(handle);
                                            }
                                            if (step == ref_chunk.first) {
                                                padded_seq.append(graph->get_subsequence(handle, offset,
                                                                                         path_chunk.second.mapping().front().position().offset() - offset));
                                                break;
                                            }
                                            else {
                                                padded_seq.append(graph->get_subsequence(handle, offset, graph->get_length(handle) - offset));
                                            }
                                            
                                            step = path_rev ? graph->get_previous_step(step) : graph->get_next_step(step);
                                            offset = 0;
                                        }
                                    }
                                    padded_seq.append(ref_seq);
                                    ref_seq = std::move(padded_seq);
                                }
                                else {
                                    size_t offset = path_chunk.second.mapping().back().position().offset();
                                    for (const auto& edit : path_chunk.second.mapping().back().edit()) {
                                        offset += edit.from_length();
                                    }
                                    step_handle_t step = ref_chunk.second;
                                    path_handle_t path = graph->get_path_handle_of_step(step);
                                    while (step != graph->path_end(path) && step != graph->path_front_end(path) &&
                                           ref_seq.size() < pad_suspicious_anchors_to_length) {
                                        
                                        handle_t handle = graph->get_handle_of_step(step);
                                        if (path_rev) {
                                            handle = graph->flip(handle);
                                        }
                                        ref_seq.append(graph->get_subsequence(handle, offset,
                                                                              min<size_t>(graph->get_length(handle),
                                                                                          offset + pad_suspicious_anchors_to_length - ref_seq.size())));
                                        step = path_rev ? graph->get_previous_step(step) : graph->get_next_step(step);
                                        offset = 0;
                                    }
                                }
#ifdef debug_anchored_surject
                                cerr << "padded extracted reference sequence to " << ref_seq << endl;
#endif
                            }
                            
                            // is the ref sequence of this tail low complexity?
                            SeqComplexity<6> trim_candidate_ref_complexity(ref_seq.begin(), ref_seq.end());
                            for (int order = 1; order <= 6 && !do_trim; ++order) {
                                if (trim_candidate_ref_complexity.p_value(order) < low_complexity_p_value) {
#ifdef debug_anchored_surject
                                    cerr << "anchor reference sequence is low complexity with order " << order << " and p-value " << trim_candidate_ref_complexity.p_value(order) << endl;
#endif
                                    do_trim = true;
                                }
                            }
                        }
                        
                        if (do_trim) {
                            
                            // figure how much we have to delete
                            size_t mappings_to_delete;
                            size_t edits_to_delete;
                            if (mapping_idx >= path_chunk.second.mapping_size()) {
                                mappings_to_delete = path_chunk.second.mapping_size();
                                edits_to_delete = 0;
                            }
                            if (left_end) {
                                mappings_to_delete = mapping_idx;
                                edits_to_delete = edit_idx;
                            }
                            else {
                                mappings_to_delete = path_chunk.second.mapping_size() - mapping_idx - 1;
                                edits_to_delete = path_chunk.second.mapping(mapping_idx).edit_size() - edit_idx - 1;
                            }
                            
#ifdef debug_anchored_surject
                            cerr << "trimming " << mappings_to_delete << " mapping and " << edits_to_delete << " edits" << endl;
#endif
                            
                            bool path_rev = (graph->get_is_reverse(graph->get_handle_of_step(ref_chunk.first))
                                             != path_chunk.second.mapping().front().position().is_reverse());
                            
                            if (left_end) {
                                
                                // trim read interval
                                path_chunk.first.first = trim_end;
                                
                                // trim aligned path
                                auto mappings = path_chunk.second.mutable_mapping();
                                mappings->erase(mappings->begin(), mappings->begin() + mappings_to_delete);
                                auto edits = mappings->front().mutable_edit();
                                size_t deleting_from_length = 0;
                                for (size_t e = 0; e < edits_to_delete; ++e) {
                                    deleting_from_length += (*edits)[e].from_length();
                                }
                                edits->erase(edits->begin(), edits->begin() + edits_to_delete);
                                auto position = mappings->front().mutable_position();
                                position->set_offset(position->offset() + deleting_from_length);
                                
                                // trim ref interval
                                for (size_t m = 0; m < mappings_to_delete; ++m) {
                                    ref_chunk.first = path_rev ? graph->get_previous_step(ref_chunk.first) : graph->get_next_step(ref_chunk.first);
                                }
                            }
                            else {
                                // trim read interval
                                path_chunk.first.second = trim_begin;
                                
                                // trim aligned path and ref interval
                                for (size_t m = 0; m < mappings_to_delete; ++m) {
                                    path_chunk.second.mutable_mapping()->pop_back();
                                    ref_chunk.second = path_rev ? graph->get_next_step(ref_chunk.second) : graph->get_previous_step(ref_chunk.second);
                                }
                                auto final_mapping = path_chunk.second.mutable_mapping(path_chunk.second.mapping_size() - 1);
                                for (size_t e = 0; e < edits_to_delete; ++e) {
                                    final_mapping->mutable_edit()->pop_back();
                                }
                            }
                            
#ifdef debug_anchored_surject
                            cerr << "result of trimming:" << endl;
                            cerr << "read[" << (path_chunk.first.first - sequence.begin()) << ":" << (path_chunk.first.second - sequence.begin()) << "] : " << string(path_chunk.first.first, path_chunk.first.second) << endl;
                            cerr << graph->get_path_name(graph->get_path_handle_of_step(ref_chunk.first)) << " : " << graph->get_position_of_step(ref_chunk.first) << "(node " << graph->get_id(graph->get_handle_of_step(ref_chunk.first)) << ") - " << graph->get_position_of_step(ref_chunk.second) << " (node " << graph->get_id(graph->get_handle_of_step(ref_chunk.second)) << ")" << endl;
                            cerr << debug_string(path_chunk.second) << endl;
#endif
                        }
                    }
                }
            }
        }
    }
    
    vector<tuple<size_t, size_t, vector<size_t>>>
    Surjector::compute_disjoint_path_intervals(const PathPositionHandleGraph* graph, const Alignment& source, path_handle_t path_handle,
                                               bool rev_strand, const vector<path_chunk_t>& path_chunks,
                                               const vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                               bool no_left_expansion, bool no_right_expansion, size_t max_gap) const {
        
        size_t path_length = graph->get_path_length(path_handle);
        
        // construct a ref path interval corresponding to each alignment path chunk
        // records of (begin, end, expanded begin, expanded end, chunk index)
        // the expanded interval represents extra sequence that may be useful for finding an alignment, but isn't directly attested
        // by the path chunks
        vector<tuple<size_t, size_t, size_t, size_t, size_t>> chunk_intervals;
        chunk_intervals.reserve(path_chunks.size());
        for (size_t i = 0; i < path_chunks.size(); ++i) {
            
            const auto& path_chunk = path_chunks[i];
            const auto& ref_chunk = ref_chunks[i];
            
            
            size_t begin_overhang = no_left_expansion ? 0 : (get_aligner()->scorer->longest_detectable_gap(source, path_chunk.first.first)
                                                            + (path_chunk.first.first - source.sequence().begin()));
            
            size_t end_overhang = no_right_expansion ? 0 : (get_aligner()->scorer->longest_detectable_gap(source, path_chunk.first.second)
                                                            + (source.sequence().end() - path_chunk.first.second));
            
            chunk_intervals.emplace_back();
            auto& chunk_interval = chunk_intervals.back();
            get<4>(chunk_interval) = i;
            
            const auto& first_pos = path_chunk.second.mapping(0).position();
            if (rev_strand) {
                size_t path_offset = (graph->get_position_of_step(ref_chunk.first)
                                      + graph->get_length(graph->get_handle_of_step(ref_chunk.first))
                                      - first_pos.offset());
                
                get<1>(chunk_interval) = min(path_offset, path_length - 1);
                get<3>(chunk_interval) = min(path_offset + begin_overhang, path_length - 1);
            }
            else {
                size_t path_offset = graph->get_position_of_step(ref_chunk.first) + first_pos.offset();
                get<0>(chunk_interval) = path_offset;
                if (begin_overhang > path_offset) {
                    // avoid underflow
                    get<2>(chunk_interval) = 0;
                }
                else {
                    get<2>(chunk_interval) = path_offset - begin_overhang;
                }
            }
            
            const auto& final_mapping = path_chunk.second.mapping(path_chunk.second.mapping_size() - 1);
            const auto& final_pos = final_mapping.position();
            if (rev_strand) {
                size_t path_offset = (graph->get_position_of_step(ref_chunk.second)
                                      + graph->get_length(graph->get_handle_of_step(ref_chunk.second))
                                      - final_pos.offset()
                                      - mapping_from_length(final_mapping));
                get<0>(chunk_interval) = path_offset;
                if (end_overhang > path_offset) {
                    // avoid underflow
                    get<2>(chunk_interval) = 0;
                }
                else {
                    get<2>(chunk_interval) = path_offset - end_overhang;
                }
            }
            else {
                size_t path_offset = (graph->get_position_of_step(ref_chunk.second)
                                      + final_pos.offset()
                                      + mapping_from_length(final_mapping));
                get<1>(chunk_interval) = min(path_offset, path_length - 1);
                get<3>(chunk_interval) = min(path_offset + end_overhang, path_length - 1);
            }
        }
        
        sort(chunk_intervals.begin(), chunk_intervals.end());

#ifdef debug_anchored_surject
        cerr << "sorted path chunk intervals:" << endl;
        for (const auto& interval : chunk_intervals) {
            cerr << get<0>(interval) << ", " << get<1>(interval) << ", " << get<2>(interval) << ", " << get<3>(interval) << ", " << get<4>(interval) << endl;
        }
#endif
        
        // sweep line to merge into a set of disjoint intervals
        vector<tuple<size_t, size_t, vector<size_t>>> disjoint_path_intervals;
        size_t curr_interval_strict_right_bound = -1;
        for (const auto& chunk_interval : chunk_intervals) {
            
            // Preserve sufficiently separated reference regions as distinct alignment
            // candidates; supplementary reporting is decided after alignment.
            if (disjoint_path_intervals.empty() ||
                curr_interval_strict_right_bound + max_gap + 1 < get<0>(chunk_interval)) {
                // make new interval
                curr_interval_strict_right_bound = get<1>(chunk_interval);
                disjoint_path_intervals.emplace_back(get<2>(chunk_interval), get<3>(chunk_interval),
                                                     vector<size_t>(1, get<4>(chunk_interval)));
            }
            else {
                // extend existing interval (using the extended intervals)
                curr_interval_strict_right_bound = max(curr_interval_strict_right_bound, get<1>(chunk_interval));
                get<0>(disjoint_path_intervals.back()) = min(get<0>(disjoint_path_intervals.back()), get<2>(chunk_interval));
                get<1>(disjoint_path_intervals.back()) = max(get<1>(disjoint_path_intervals.back()), get<3>(chunk_interval));
                get<2>(disjoint_path_intervals.back()).push_back(get<4>(chunk_interval));
            }
        }
        
        return disjoint_path_intervals;
    }

    void Surjector::set_path_position(const PathPositionHandleGraph* graph, const pos_t& init_surj_pos, const pos_t& final_surj_pos,
                                      const step_handle_t& range_begin, const step_handle_t& range_end,
                                      bool rev_strand, string& path_name_out, int64_t& path_pos_out, bool& path_rev_out) const {

        
        assert(graph->get_path_handle_of_step(range_begin) == graph->get_path_handle_of_step(range_end));
        
        if (range_begin == graph->path_end(graph->get_path_handle_of_step(range_begin))
            && range_begin == graph->path_end(graph->get_path_handle_of_step(range_end))) {
            // sentinel for unmapped
            path_name_out = "";
            path_pos_out = -1;
            path_rev_out = false;
        }
        else {
#if defined(debug_anchored_surject) || defined(debug_spliced_surject)
            cerr << "setting position with initial position " << init_surj_pos << " and final position " << final_surj_pos << " based on range:" << endl;
            cerr << "\tbegin: id " << graph->get_id(graph->get_handle_of_step(range_begin)) << ", rev " << graph->get_is_reverse(graph->get_handle_of_step(range_begin)) << ", pos " << graph->get_position_of_step(range_begin) << endl;
            cerr << "\tend: id " << graph->get_id(graph->get_handle_of_step(range_end)) << ", rev " << graph->get_is_reverse(graph->get_handle_of_step(range_end)) << ", pos " << graph->get_position_of_step(range_end) << endl;
#endif
            
            // the path name
            path_name_out = graph->get_path_name(graph->get_path_handle_of_step(range_begin));
            path_rev_out = rev_strand;
            
            // are we on the reverse strand?
            size_t path_pos_begin = graph->get_position_of_step(range_begin);
            size_t path_pos_end = graph->get_position_of_step(range_end);
            
            // the path offset
            if (rev_strand) {
                path_pos_out = (path_pos_end + graph->get_length(graph->get_handle_of_step(range_end))
                                - offset(final_surj_pos));
            }
            else {
                path_pos_out = path_pos_begin + offset(init_surj_pos);
            }
        }
    }
    
    Alignment Surjector::make_null_alignment(const Alignment& source) {
        Alignment null;
        null.set_name(source.name());
        null.set_sequence(source.sequence());
        null.set_quality(source.quality());
        null.set_read_group(source.read_group());
        null.set_sample_name(source.sample_name());
        null.set_is_secondary(source.is_secondary());
        null.set_mapping_quality(0);
        if (source.has_fragment_next()) {
            *null.mutable_fragment_next() = source.fragment_next();
        }
        if (source.has_fragment_prev()) {
            *null.mutable_fragment_prev() = source.fragment_prev();
        }
        *null.mutable_annotation() = source.annotation();
        return null;
    }

    multipath_alignment_t Surjector::make_null_mp_alignment(const string& src_sequence,
                                                            const string& src_quality) {
        multipath_alignment_t null;
        null.set_sequence(src_sequence);
        null.set_quality(src_quality);
        null.set_mapping_quality(0);
        return null;
    }

    void Surjector::annotate_graph_cigar(vector<Alignment>& surjections, const Alignment& source, const vector<tuple<string, int64_t, bool>>& positions) const {
        if (source.path().mapping_size() == 0) {
            return;
        }
        for (size_t i = 0; i < surjections.size(); ++i) {
            set_annotation(surjections[i], "graph_cigar", graph_cs_cigar(source, *graph, get<2>(positions[i])));
        }
    }

    void Surjector::annotate_graph_cigar(vector<multipath_alignment_t>& surjections, const multipath_alignment_t& source, 
                                         const vector<tuple<string, int64_t, bool>>& positions) const {
        
        // TODO: repetitive with Alignment version
        Alignment opt;
        optimal_alignment(source, opt, false);
        if (opt.path().mapping_size() == 0) {
            return;
        }
        for (size_t i = 0; i < surjections.size(); ++i) {
            surjections[i].set_annotation("graph_cigar", graph_cs_cigar(opt, *graph, get<2>(positions[i])));
        }
    }

    template<>
    int32_t Surjector::get_score(const Alignment& aln) {
        return aln.score();
    }
    template<>
    int32_t Surjector::get_score(const multipath_alignment_t& mp_aln) {
        return optimal_alignment_score(mp_aln);
    }
    
    template<>
    size_t Surjector::count_mismatches(const Alignment& aln) {
        size_t mismatches = 0;
        for (size_t i = 0; i < aln.path().mapping_size(); ++i) {
            const auto& mapping = aln.path().mapping(i);
            for (size_t j = 0; j < mapping.edit_size(); ++j) {
                const auto& edit = mapping.edit(j);
                if (edit.to_length() == 0 || (edit.from_length() == edit.to_length() && !edit.sequence().empty()) ||
                    (edit.from_length() == 0 && !((i == 0 && j == 0) || (i + 1 == aln.path().mapping_size() && j + 1 == mapping.edit_size())))) {
                    mismatches += max(edit.from_length(), edit.to_length());
                }
            }
        }
        return mismatches;
    }
    
    template<>
    size_t Surjector::count_mismatches(const multipath_alignment_t& mp_aln) {
        size_t mismatches = 0;
        for (size_t i = 0; i < mp_aln.subpath_size(); ++i) {
            const auto& path = mp_aln.subpath(i).path();
            for (size_t j = 0; j < path.mapping_size(); ++j) {
                const auto& mapping = path.mapping(j);
                for (size_t k = 0; k < mapping.edit_size(); ++k) {
                    const auto& edit = mapping.edit(k);
                    if (edit.to_length() == 0 || (edit.from_length() == edit.to_length() && !edit.sequence().empty()) ||
                        (edit.from_length() == 0 && !((i == 0 && j == 0 && k == 0) || (i + 1 == mp_aln.subpath_size() && j + 1 == mapping.edit_size() && k + 1 == mapping.edit_size())))) {
                        mismatches += max(edit.from_length(), edit.to_length());
                    }
                }
            }
        }
        return mismatches;
    }

    template<>
    vector<pair<int, char>> Surjector::get_cigar(const Alignment& surjected, const tuple<string, int64_t, bool>& position, 
                                                 const PathPositionHandleGraph& graph, bool spliced) const {
        vector<pair<int, char>> cigar;
        if (spliced) {
            cigar = std::move(spliced_cigar_against_path(surjected, graph, get<0>(position), get<1>(position), get<2>(position), min_splice_length));
        }
        else {
            // note: the path_len argument is only used when suppressing softclips, so we can get away with providing a dummy here
            // which allows us to not need the full path length from the sequence dictionary
            int64_t offset = get<1>(position);
            cigar = std::move(cigar_against_path(surjected, get<2>(position), offset, 0, 0));
        }
        return cigar;
    }

    template<>
    vector<pair<int, char>> Surjector::get_cigar(const multipath_alignment_t& surjected, const tuple<string, int64_t, bool>& position, 
                                                 const PathPositionHandleGraph& graph, bool spliced) const {
        return cigar_against_path(surjected, get<0>(position), get<2>(position), get<1>(position), graph, min_splice_length);
    }

    template<>
    void Surjector::set_is_secondary(Alignment& aln, bool value) {
        aln.set_is_secondary(value);
    }

    template<>
    void Surjector::set_is_secondary(multipath_alignment_t& aln, bool value) {
        aln.set_annotation("secondary", value);
    }
    
    template<>
    bool Surjector::get_is_secondary(const Alignment& aln) {
        return aln.is_secondary();
    }

    template<>
    bool Surjector::get_is_secondary(const multipath_alignment_t& aln) {
        if (!aln.has_annotation("secondary")) {
            return false;
        }
        auto annotation = aln.get_annotation("secondary");
        assert(annotation.first == multipath_alignment_t::Bool);
        return *((bool*) annotation.second);
    }

    template<>
    bool Surjector::get_is_mapped(const Alignment& aln) {
        return is_mapped(aln);
    }

    template<>
    bool Surjector::get_is_mapped(const multipath_alignment_t& aln) {
        for (size_t i = 0; i < aln.subpath_size(); ++i) {
            if (aln.subpath(i).path().mapping_size() != 0) {
                return true;
            }
        }
        return false;
    }

    template<>
    string Surjector::get_read_name(const Alignment& aln) {
        return aln.name();
    }

    template<>
    string Surjector::get_read_name(const multipath_alignment_t& aln) {
        // multipath_alignment_t doesn't have a read name.
        return "";
    }

    template<class AlnType>
    bool Surjector::rescue_secondary_if_primary_unmapped(vector<AlnType>& surjected_group) const {

        if (!tag_secondary_with_unmapped_primary && !promote_secondary_with_unmapped_primary) {
            return false;
        }

        // Find the primary: the first member that is neither secondary nor supplementary.
        int64_t primary_idx = -1;
        for (size_t i = 0; i < surjected_group.size() && primary_idx < 0; ++i) {
            if (!get_is_secondary(surjected_group[i]) && !is_supplementary(surjected_group[i])) {
                primary_idx = i;
            }
        }
        if (primary_idx < 0 || get_is_mapped(surjected_group[primary_idx])) {
            // There is no primary, or it surjected successfully; nothing to do.
            return false;
        }

        // Look for the best-scoring mapped secondary. Supplementary alignments can't stand in for a primary.
        // Break ties toward higher mapping quality for determinism.
        int64_t best_idx = -1;
        pair<int32_t, int32_t> best_rank;
        for (size_t i = 0; i < surjected_group.size(); ++i) {
            const AlnType& candidate = surjected_group[i];
            if ((int64_t) i == primary_idx || !get_is_mapped(candidate) || is_supplementary(candidate)) {
                continue;
            }
            pair<int32_t, int32_t> rank(get_score(candidate), candidate.mapping_quality());
            if (best_idx < 0 || rank > best_rank) {
                best_idx = i;
                best_rank = rank;
            }
        }
        if (best_idx < 0) {
            // Warn once so the user knows why an expected rescue didn't happen.
            if (!warned_about_no_rescuable_secondary.test_and_set()) {
                #pragma omp critical (cerr)
                {
                    cerr << "warning:[Surjector] cannot find a surjectable secondary alignment to rescue for "
                         << "read \"" << get_read_name(surjected_group[primary_idx]) << "\" with an unmapped primary alignment.";
                    if (warn_about_input_collation) {
                        cerr << " Ensure the input is collated by read name so that secondary "
                             << "alignments are grouped with their primary alignment.";
                    }
                    cerr << " Suppressing further warnings." << endl;
                }
            }
            return false;
        }

        set_annotation<bool>(surjected_group[best_idx], "rescued_secondary", true);
        if (promote_secondary_with_unmapped_primary) {
            set_is_secondary(surjected_group[best_idx], false);
        }
        return true;
    }

    template<class AlnType>
    bool Surjector::rescue_secondary_pair_if_primary_unmapped(vector<AlnType>& surjected1,
                                                              vector<AlnType>& surjected2) const {

        if (!tag_secondary_with_unmapped_primary && !promote_secondary_with_unmapped_primary) {
            return false;
        }

        // The two mate vectors must be index-aligned (mate 1 and mate 2 of the
        // same alignment pair share an index). If they somehow aren't, do
        // nothing rather than risk mispairing mates.
        if (surjected1.size() != surjected2.size()) {
            return false;
        }

        // Find the primary pair: the first one that is not secondary.
        int64_t primary_idx = -1;
        for (size_t k = 0; k < surjected1.size() && primary_idx < 0; ++k) {
            if (!get_is_secondary(surjected1[k])) {
                primary_idx = k;
            }
        }

        // Only act when BOTH mates of the primary pair failed to surject. A
        // half-mapped primary pair is a valid SAM state and is left alone.
        if (primary_idx < 0 || get_is_mapped(surjected1[primary_idx]) || get_is_mapped(surjected2[primary_idx])) {
            return false;
        }

        // Find the best secondary pair to rescue. A candidate is eligible if at
        // least one of its mates surjected. Rank by summed mapped-mate score;
        // break ties toward fully-mapped pairs, then toward higher summed
        // mapping quality, for determinism.
        int64_t best_idx = -1;
        tuple<int32_t, bool, int32_t> best_rank;
        for (size_t k = 0; k < surjected1.size(); ++k) {
            bool mapped1 = get_is_mapped(surjected1[k]);
            bool mapped2 = get_is_mapped(surjected2[k]);
            if ((int64_t) k == primary_idx || (!mapped1 && !mapped2)) {
                continue;
            }
            tuple<int32_t, bool, int32_t> rank(
                (mapped1 ? get_score(surjected1[k]) : 0) + (mapped2 ? get_score(surjected2[k]) : 0),
                mapped1 && mapped2,
                (mapped1 ? surjected1[k].mapping_quality() : 0) + (mapped2 ? surjected2[k].mapping_quality() : 0));
            if (best_idx < 0 || rank > best_rank) {
                best_idx = k;
                best_rank = rank;
            }
        }
        if (best_idx < 0) {
            // Warn once so the user knows why an expected rescue didn't happen.
            if (!warned_about_no_rescuable_secondary.test_and_set()) {
                #pragma omp critical (cerr)
                {
                    cerr << "warning:[Surjector] cannot find a surjectable secondary alignment to rescue for "
                         << "read pair \"" << get_read_name(surjected1[primary_idx]) << "\" with an unmapped primary alignment.";
                    if (warn_about_input_collation) {
                        cerr << " Ensure the input is collated by read name so that secondary "
                             << "alignments are grouped with their primary alignment.";
                    }
                    cerr << " Suppressing further warnings." << endl;
                }
            }
            return false;
        }

        set_annotation<bool>(surjected1[best_idx], "rescued_secondary", true);
        set_annotation<bool>(surjected2[best_idx], "rescued_secondary", true);
        if (promote_secondary_with_unmapped_primary) {
            set_is_secondary(surjected1[best_idx], false);
            set_is_secondary(surjected2[best_idx], false);
        }
        return true;
    }

    template bool Surjector::rescue_secondary_if_primary_unmapped(vector<Alignment>&) const;
    template bool Surjector::rescue_secondary_if_primary_unmapped(vector<multipath_alignment_t>&) const;
    template bool Surjector::rescue_secondary_pair_if_primary_unmapped(vector<Alignment>&, vector<Alignment>&) const;
    template bool Surjector::rescue_secondary_pair_if_primary_unmapped(vector<multipath_alignment_t>&, vector<multipath_alignment_t>&) const;

    vector<tuple<Alignment, size_t, size_t>> Surjector::generate_hard_clipped_alignments(const Alignment& source) const {
        
#ifdef debug_anchored_surject
        cerr << "alignment has mapper-identified supplementaries:" << endl;
        for (const auto& aln : source.supplementary()) {
            cerr << pb2json(aln) << endl;
        }
#endif
        
        vector<tuple<Alignment, size_t, size_t>> clipped_alns;
        clipped_alns.reserve(source.supplementary_size() + 1);
        
        // collect the supplementary intervals (begin, end, idx)
        vector<tuple<size_t, size_t, size_t>> suppl_intervals;
        suppl_intervals.reserve(source.supplementary_size() + 1);
        for (size_t i = 0; i < source.supplementary_size(); ++i) {
            const auto& suppl = source.supplementary(i);
            auto interval = aligned_interval(suppl);
            if (interval.second < interval.first) {
                // unaligned -- TODO: this shouldn't ever happen though, remove this?
                continue;
            }
            suppl_intervals.emplace_back(interval.first, interval.second, i);
        }
        auto primary_interval = aligned_interval(source);
        suppl_intervals.emplace_back(primary_interval.first, primary_interval.second, numeric_limits<size_t>::max());
        sort(suppl_intervals.begin(), suppl_intervals.end());
        
        // make hard-clipped Alignments
        for (size_t i = 0; i < suppl_intervals.size(); ++i) {
            
            const auto& interval = suppl_intervals[i];
            const auto& unclipped = get<2>(interval) < source.supplementary_size() ? source.supplementary(get<2>(interval)) : source;
            
            clipped_alns.emplace_back();
            auto& clipped = get<0>(clipped_alns.back());
            
            // copy over metadata
            clipped.set_score(unclipped.score());
            clipped.set_mapping_quality(unclipped.mapping_quality());
            clipped.set_name(source.name());
            clipped.set_read_group(source.read_group());
            clipped.set_sample_name(source.sample_name());
            clipped.set_is_secondary(source.is_secondary());
            if (source.has_fragment_next()) {
                *clipped.mutable_fragment_next() = source.fragment_next();
            }
            if (source.has_fragment_prev()) {
                *clipped.mutable_fragment_prev() = source.fragment_prev();
            }
            // TODO: Adjust full-read tail annotations to each supplementary piece's
            // clipped interval. Unchanged lengths can exceed the piece or prune the
            // wrong anchors; clamping prevents oversized lengths but does not fix coordinates.
            *clipped.mutable_annotation() = source.annotation();
            
            if (&unclipped != &source) {
                set_annotation<bool>(clipped, "supplementary", true);
            }
            
            // possibly expand the sequence interval into "unclaimed" adjacent sequence
            size_t left_bnd = i != 0 ? get<1>(suppl_intervals[i - 1]) : 0;
            size_t right_bnd = i + 1 < suppl_intervals.size() ? get<0>(suppl_intervals[i + 1]) : source.sequence().size();
            size_t subseq_begin = min(left_bnd, get<0>(interval));
            size_t subseq_end = max(right_bnd, get<1>(interval));
            get<1>(clipped_alns.back()) = subseq_begin;
            get<2>(clipped_alns.back()) = subseq_end;
            
#ifdef debug_anchored_surject
            cerr << "hard clipping ";
            if (get<2>(interval) >= source.supplementary_size()) {
                cerr << "primary alignment";
            }
            else {
                cerr << "supplementary " << get<2>(interval);
            }
            cerr << " to the interval " << subseq_begin << ":" << subseq_end << " for surjection" << endl;
#endif
            
            // make the clipped sequence
            clipped.set_sequence(source.sequence().substr(subseq_begin, subseq_end - subseq_begin));
            if (!source.quality().empty()) {
                clipped.set_quality(source.quality().substr(subseq_begin, subseq_end - subseq_begin));
            }
            
            auto clipped_path = clipped.mutable_path();
            const auto& unclipped_path = unclipped.path();
            for (size_t m = 0; m < unclipped_path.mapping_size(); ++m) {
                const auto& unclipped_mapping = unclipped_path.mapping(m);
                auto clipped_mapping = clipped_path->add_mapping();
                *clipped_mapping->mutable_position() = unclipped_mapping.position();
                if (m != 0 && m + 1 != unclipped_path.mapping_size()) {
                    // internal mapping
                    *clipped_mapping = unclipped_mapping;
                    clipped_mapping->set_rank(clipped_path->mapping_size());
                }
                else {
                    // first and/or last mapping
                    for (size_t e = 0; e < unclipped_mapping.edit_size(); ++e) {
                        if (m == 0 && e == 0 && subseq_begin != 0) {
                            // initial hard-clip
                            const auto& softclip_edit = unclipped_mapping.edit(e);
                            assert(softclip_edit.from_length() == 0);
                            if (subseq_begin < softclip_edit.to_length()) {
                                auto clipped_edit = clipped_mapping->add_edit();
                                clipped_edit->set_from_length(0);
                                clipped_edit->set_to_length(softclip_edit.to_length() - subseq_begin);
                                clipped_edit->set_sequence(softclip_edit.sequence().substr(softclip_edit.to_length() - clipped_edit->to_length(), clipped_edit->to_length()));
                            }
                        }
                        else if (m + 1 == unclipped_path.mapping_size() && e + 1 == unclipped_mapping.edit_size()
                                 && subseq_end != source.sequence().size()) {
                            // final hard-clip
                            const auto& softclip_edit = unclipped_mapping.edit(e);
                            assert(softclip_edit.from_length() == 0);
                            if (source.sequence().size() - softclip_edit.to_length() < subseq_end) {
                                auto clipped_edit = clipped_mapping->add_edit();
                                clipped_edit->set_from_length(0);
                                clipped_edit->set_to_length(subseq_end + softclip_edit.to_length() - source.sequence().size());
                                clipped_edit->set_sequence(softclip_edit.sequence().substr(0, clipped_edit->to_length()));
                            }
                        }
                        else {
                            // internal edit
                            *clipped_mapping->add_edit() = unclipped_mapping.edit(e);
                        }
                    }
                    
                    if (clipped_mapping->edit_size() == 0) {
                        // the only edits were filtered out, don't leave an empty mapping
                        clipped_path->mutable_mapping()->RemoveLast();
                    }
                    else {
                        clipped_mapping->set_rank(clipped_path->mapping_size());
                    }
                }
            }
#ifdef debug_anchored_surject
            cerr << "hard-clipped surjection input:" << endl;
            cerr << pb2json(clipped) << endl;
#endif
        }
        
        return clipped_alns;
    }

    void Surjector::restore_hard_clips(vector<Alignment>& clipped_surjected, const Alignment& source, size_t subseq_begin, size_t subseq_end) const {
        // restore soft-clips
        for (size_t j = 0; j < clipped_surjected.size(); ++j) {
            auto& clipped_surj = clipped_surjected[j];
            
            clipped_surj.set_sequence(source.sequence());
            clipped_surj.set_quality(source.quality());
            
            if (clipped_surj.path().mapping_size() != 0) {
                
                if (subseq_begin != 0) {
                    // restore a softclip on the front
                    auto first_mapping = clipped_surj.mutable_path()->mutable_mapping(0);
                    auto first_edit = first_mapping->mutable_edit(0);
                    if (first_edit->from_length() == 0) {
                        first_edit->set_sequence(clipped_surj.sequence().substr(0, subseq_begin) + first_edit->sequence());
                        first_edit->set_to_length(first_edit->sequence().size());
                    }
                    else {
                        auto softclip_edit = first_mapping->add_edit();
                        softclip_edit->set_from_length(0);
                        softclip_edit->set_to_length(subseq_begin);
                        softclip_edit->set_sequence(clipped_surj.sequence().substr(0, subseq_begin));
                        // move it to the front
                        for (size_t k = first_mapping->edit_size() - 1; k > 0; --k) {
                            first_mapping->mutable_edit()->SwapElements(k, k - 1);
                        }
                    }
                }
                if (subseq_end != source.sequence().size()) {
                    // restore a softclip on the back
                    auto final_mapping = clipped_surj.mutable_path()->mutable_mapping(clipped_surj.path().mapping_size() - 1);
                    auto final_edit = final_mapping->mutable_edit(final_mapping->edit_size() - 1);
                    if (final_edit->from_length() == 0) {
                        final_edit->set_sequence(final_edit->sequence() +
                                                 clipped_surj.sequence().substr(subseq_end, clipped_surj.sequence().size() - subseq_end));
                        final_edit->set_to_length(final_edit->sequence().size());
                    }
                    else {
                        auto softclip_edit = final_mapping->add_edit();
                        softclip_edit->set_from_length(0);
                        softclip_edit->set_sequence(clipped_surj.sequence().substr(subseq_end, clipped_surj.sequence().size() - subseq_end));
                        softclip_edit->set_to_length(softclip_edit->sequence().size());
                    }
                }
            }
        }
    }

    string Surjector::update_tag_string_for_SA(const string& tags, const string& sa_val) {
        string return_val;
        if (tags.empty()) {
            // no tags at all
            return_val = "SA:Z:" + sa_val;
        }
        else {
            auto split = split_delims(tags, whitespace);
            size_t sa_idx = -1;
            for (size_t i = 0; i < split.size(); ++i) {
                if (split[i].substr(0, 2) == "SA") {
                    sa_idx = i;
                    break;
                }
            }
            if (sa_idx == -1) {
                // no SA tag
                return_val = tags + "\tSA:Z:" + sa_val;
            }
            else {
                // add onto SA existing tag
                split[sa_idx] += sa_val;
                stringstream strm;
                for (size_t i = 0; i < split.size(); ++i) {
                    if (i) {
                        strm << '\t';
                    }
                    strm << split[i];
                }
                return_val = strm.str();
            }
        }
        return return_val;
    }
    tuple<string, int64_t, bool, size_t, bool> Surjector::nearest_ref_pos(const multipath_alignment_t& source, const PathPositionHandleGraph* graph,
                                                                          const unordered_set<path_handle_t>& paths) const {
        Alignment opt;
        optimal_alignment(source, opt);
        return nearest_ref_pos(opt, graph, paths);
    }

    tuple<string, int64_t, bool, size_t, bool> Surjector::nearest_ref_pos(const Alignment& source, const PathPositionHandleGraph* graph,
                                                                          const unordered_set<path_handle_t>& paths) const {

        assert(source.path().mapping_size() != 0);

#ifdef debug_anchored_surject
        cerr << "identifying nearest reference position for a failed surjection" << endl;
#endif

        tuple<string, int64_t, bool, size_t, bool> return_val("", -1, false, 0, false);

        

        // traverse to the nearest reference path from both the start and end of the alignment
        std::function<bool(const path_handle_t&)> path_filter = [&](const path_handle_t& path) -> bool {
            return paths.count(path);
        };

        // find the first and last mappings that have aligned bases
        size_t initial_idx = 0;
        {
            size_t edit_idx = 0;
            while (source.path().mapping(initial_idx).edit(edit_idx).from_length() == 0) {
                ++edit_idx;
                if (edit_idx == source.path().mapping(initial_idx).edit_size()) {
                    ++initial_idx;
                    edit_idx = 0;
                }
            }
        }
        size_t final_idx = source.path().mapping_size() - 1;
        {
            size_t edit_idx = source.path().mapping(final_idx).edit_size() - 1;
            while (source.path().mapping(final_idx).edit(edit_idx).from_length() == 0) {
                if (edit_idx == 0) {
                    --final_idx;
                    edit_idx = source.path().mapping(final_idx).edit_size() - 1;
                }
                else {
                    --edit_idx;
                }
            }
        }
        pos_t initial_pos = make_pos_t(source.path().mapping(initial_idx).position());
        pos_t final_pos = make_pos_t(source.path().mapping(final_idx).position());
        get_offset(final_pos) += mapping_from_length(source.path().mapping(final_idx));

        pair<size_t, bool> initial_search_trav, final_search_trav;
        auto initial_offset_collection = algorithms::nearest_offsets_in_paths(graph, initial_pos, 
            off_reference_pos_search_limit, {PathSense::REFERENCE, PathSense::GENERIC}, &path_filter, false, &initial_search_trav);
        auto final_offset_collection = algorithms::nearest_offsets_in_paths(graph, final_pos, 
            off_reference_pos_search_limit, {PathSense::REFERENCE, PathSense::GENERIC}, &path_filter, false, &final_search_trav);
        
#ifdef debug_anchored_surject
        cerr << "initial traversal from " << initial_pos << " found path(s) at dist " <<  initial_search_trav.first << ", leftward? " << initial_search_trav.second << endl;
        for (const auto& rec : initial_offset_collection) {
            cerr << '\t' << graph->get_path_name(rec.first) << ':';
            for (const auto& path_pos : rec.second) {
                cerr << ' ' << path_pos.first << (path_pos.second ? '-' : '+');
            }
            cerr << endl;
        }
        cerr << "final traversal from " << final_pos << " found path(s) at dist " <<  final_search_trav.first << ", leftward? " << final_search_trav.second << endl;
        for (const auto& rec : final_offset_collection) {
            cerr << '\t' << graph->get_path_name(rec.first) << ':';
            for (const auto& path_pos : rec.second) {
                cerr << ' ' << path_pos.first << (path_pos.second ? '-' : '+');
            }
            cerr << endl;
        }
#endif
        
        // choose the nearest position that gives us the most consistent traversal distance
        bool chose_initial = true;
        auto choice = initial_offset_collection.end();
        size_t which_pos = -1;
        for (bool initial : {true, false}) {
            auto& offset_collection = initial ? initial_offset_collection : final_offset_collection;
            const auto& trav = initial ? initial_search_trav : final_search_trav;
            for (auto it = offset_collection.begin(); it != offset_collection.end(); ++it) {
                for (size_t i = 0; i < it->second.size(); ++i) {
                    if (choice == initial_offset_collection.end()) {
                        // first option we've considered
                        choice = it;
                        chose_initial = initial;
                        which_pos = i;
                    }
                    else {
                        const auto& choice_path_pos = choice->second[which_pos];
                        const auto& choice_trav = chose_initial ? initial_search_trav : final_search_trav;
                        const auto& path_pos = it->second[i];
                        if (initial != path_pos.second && chose_initial == choice_path_pos.second) {
                            // choose the read end that is in the direction of the upstream orientation of the reference
                            choice = it;
                            chose_initial = initial;
                            which_pos = i;
                        }
                        else if (!(chose_initial != choice_path_pos.second && initial == path_pos.second) &&
                                 make_tuple(trav, graph->get_path_name(it->first), path_pos) 
                                  < make_tuple(choice_trav, graph->get_path_name(choice->first), choice_path_pos)) {
                            // make an arbitrary but consistent choice among the remaining options  
                            choice = it;
                            chose_initial = initial;
                            which_pos = i;
                        }
                    }
                }
            }
        }

        if (choice != initial_offset_collection.end()) {
            // construct the return value

#ifdef debug_anchored_surject
            cerr << "chose pos from " << (chose_initial ? "initial" : "final" ) << " pos traversal " << graph->get_path_name(choice->first) << ":" << choice->second[which_pos].first << (choice->second[which_pos].second ? '-' : '+') << endl;
#endif

            // construct the NR position
            get<1>(return_val) = choice->second[which_pos].first;
            get<2>(return_val) = choice->second[which_pos].second;
            auto range = graph->get_subrange(choice->first);
            if (range != PathMetadata::NO_SUBRANGE) {
                // apply the offset of this sub-interval of the full path
                get<1>(return_val) += range.first;
                // strip the range out of the path name
                get<0>(return_val) = graph->create_path_name(graph->get_sense(choice->first),
                                                             graph->get_sample_name(choice->first),
                                                             graph->get_locus_name(choice->first),
                                                             graph->get_haplotype(choice->first),
                                                             graph->get_phase_block(choice->first),
                                                             PathMetadata::NO_SUBRANGE);

            }
            else {
                // no sub-range to deal with, just get the path name as is
                get<0>(return_val) = graph->get_path_name(choice->first);
            }

            // record the traversal to the NR position
            const auto& trav = chose_initial ? initial_search_trav : final_search_trav;
            get<3>(return_val) = trav.first;
            // left is toward low coordinates for forward, right for reverse
            get<4>(return_val) = (trav.second != get<2>(return_val));
            if (get<2>(return_val) == chose_initial) {
                // we chose the traversal that is more downstream on this path strand, so we adjust
                // the traversal length by the path length of the alignment
                get<3>(return_val) += alignment_from_length(source);
            }
#ifdef debug_anchored_surject
            cerr << "constructed return value: " << get<0>(return_val) << ", " << get<1>(return_val) << ", " << get<2>(return_val) << ", " << get<3>(return_val) << ", " << get<4>(return_val) << endl;
#endif
        }

        return return_val;
    }
}


