/**
 * \file alignment_emitter.cpp
 *
 * Implements a system for emitting alignments and groups of alignments in multiple formats.
 */

#include "hts_alignment_emitter.hpp"
#include "surjecting_alignment_emitter.hpp"
#include "back_translating_alignment_emitter.hpp"
#include "alignment.hpp"
#include "vg/io/json2pb.h"
#include "algorithms/find_translation.hpp"
#include <vg/io/hfile_cppstream.hpp>
#include <vg/io/stream.hpp>
#include "crash.hpp"
#include "gref.hpp"

#include <sstream>

//#define debug

namespace vg {
using namespace std;

unique_ptr<AlignmentEmitter> get_alignment_emitter(const string& filename, const string& format,
                                                   const SequenceDictionary& paths, size_t max_threads,
                                                   const HandleGraph* graph, int flags) {

    
    unique_ptr<AlignmentEmitter> emitter;
    
    if (format == "SAM" || format == "BAM" || format == "CRAM") {
        // We are doing linear HTSLib output
        
        // Make sure we actually have a PathPositionalHandleGraph
        const PathPositionHandleGraph* path_graph = dynamic_cast<const PathPositionHandleGraph*>(graph);
        if (path_graph == nullptr) {
            cerr << "error[vg::get_alignment_emitter]: No graph available supporting path length queries needed for " << format << " output." << endl;
            exit(1);
        }
        
        // Find the subpaths in the dictionary        
        unordered_map<string, size_t> subpath_to_index = index_sequence_dictionary(paths);
    
        if (flags & ALIGNMENT_EMITTER_FLAG_HTS_SPLICED) {
            // Use a splicing emitter as the final emitter
            emitter = make_unique<SplicedHTSAlignmentEmitter>(filename, format, paths, subpath_to_index, *path_graph, max_threads);
        } else {
            // Use a normal emitter
            emitter = make_unique<HTSAlignmentEmitter>(filename, format, paths, subpath_to_index, max_threads);
        }
        
        if (!(flags & ALIGNMENT_EMITTER_FLAG_HTS_RAW)) {
            // Need to surject
            
            // Make a set of the path handles to surject into
            unordered_set<path_handle_t> target_paths;
            for (const auto& path_info : paths) {
                target_paths.insert(path_info.path_handle);
            }
            // Interpose a surjecting AlignmentEmitter
            emitter = make_unique<SurjectingAlignmentEmitter>(path_graph, target_paths, std::move(emitter),
                flags & ALIGNMENT_EMITTER_FLAG_HTS_PRUNE_SUSPICIOUS_ANCHORS,
                flags & ALIGNMENT_EMITTER_FLAG_HTS_ADD_GRAPH_ALIGNMENT_TAG,
                flags & ALIGNMENT_EMITTER_FLAG_HTS_SUPPLEMENTARY,
                flags & ALIGNMENT_EMITTER_FLAG_HTS_OFF_REF_POSITION,
                flags & ALIGNMENT_EMITTER_FLAG_HTS_LEFT_ALIGN);
        }
    
    } else {
        // The non-HTSlib formats don't actually use the path name and length info.
        // See https://github.com/vgteam/libvgio/issues/34
        
        const NamedNodeBackTranslation* translation = nullptr;
        if (flags & ALIGNMENT_EMITTER_FLAG_VG_USE_SEGMENT_NAMES) {
            // Need to translate from node IDs to segment names
            
            translation = vg::algorithms::find_translation(graph);
            if (translation == nullptr) {
                cerr << "error[vg::get_alignment_emitter]: No graph available supporting translation to named-segment space" << endl;
                exit(1);
            }
        }
        
        // TODO: Push some logic here into libvgio? Or move this top function out of hts_alignment_emitter.cpp?
        // TODO: Only GAF actually handles the translation in the emitter right now.
        // TODO: Move BackTranslatingAlignmentEmitter to libvgio so they all can and we don't have to sniff format here.
        emitter = get_non_hts_alignment_emitter(filename, format, {}, max_threads, graph, translation);
        if (translation && format != "GAF") {
            // Need to translate from node IDs to segment names beforehand.
            // Interpose a translating AlignmentEmitter
            emitter = make_unique<BackTranslatingAlignmentEmitter>(translation, std::move(emitter));
        }
    }
    
    return emitter;
}

std::unordered_map<string, size_t> index_sequence_dictionary(const SequenceDictionary& paths) {
    // Map from subpath name to index in the sequence dictionary        
    unordered_map<string, size_t> subpath_to_index;
    for (size_t i = 0; i < paths.size(); i++) {
        subpath_to_index.emplace(paths[i].path_name, i);
    }
    return subpath_to_index;
}

SequenceDictionary get_sequence_dictionary(const string& filename, const vector<string>& path_names, const std::unordered_set<std::string>& reference_samples, const PathPositionHandleGraph& graph) {

    // TODO: We assume we're using the one true default path metadata <-> name mapping
    
    // Subpath support: map to paths from their base name without a subrange.
    // Includes full-length paths if they exist, and subrange-bearing paths otherwise.
    unordered_map<string, vector<path_handle_t>> base_path_to_subpaths;
    
    // Parse the input base paths into this list, in order.
    std::vector<std::string> input_names;
    // This will store base path length by name. Base paths with missing
    // lengths still needing to be computed won't have entries.
    std::unordered_map<std::string, int64_t> input_lengths;
    // This will store base path md5 sum by name. Base paths with no known MD5
    // sum will not have an entry.
    std::unordered_map<std::string, std::string> input_md5_sums;

    // Should we print path subrange warnings?
    bool print_subrange_warnings = true;
    
    // When we get a sequence and possibly its length (or -1 if no length is
    // known) and hash (or ""), put it in the mappings.
    // Can optionally provide a file name for error reporting.
    auto handle_sequence = [&](const std::string& sequence_name, int64_t length, std::string sequence_md5_sum, const std::string* filename) {
        if (graph.has_path(sequence_name)) {
            // If the graph does have a path by this exact name, grab it.
            path_handle_t path = graph.get_path_handle(sequence_name);

            // See if we're actually a subpath and get the base path name.
            subrange_t subrange;
            std::string base_path_name = Paths::strip_subrange(sequence_name, &subrange);

            if (subrange == PathMetadata::NO_SUBRANGE) {
                // We're a full path, check length

                int64_t path_length = graph.get_path_length(path);

                if (length == -1) {
                    // We need to infer the length
                    length = path_length;
                } else if (path_length != length) {
                    // Length was given but doesn't match
                    cerr << "error:[vg::get_sequence_dictionary] Graph contains a path " << sequence_name << " of length " << path_length
                         << " but should have a length of " << length;
                    if (filename) {
                        // Report the source file.
                        cerr << " from sequence dictionary in " << *filename;
                    }
                    cerr << endl;
                    exit(1);
                }
            } else {
                // The user is asking explicitly to surject to a path that is a
                // subrange of some other logical path, like
                // GRCh38#0#chr1[1000-2000]. That's weird.
                if (print_subrange_warnings) {
                    cerr << "warning:[vg::get_sequence_dictionary] Path " << sequence_name;
                    if (filename) {
                        // Report the source file.
                        cerr << " from sequence dictionary in " << *filename;
                    }
                    cerr << " looks like part of a path. Output coordinates will be in " << base_path_name << " instead. Suppressing further warnings." << endl;
                    print_subrange_warnings = false;
                }
                // Throw away any length and hash info we got; we need to use the right values for the base path we'll actually use.
                length = -1;
                sequence_md5_sum.clear();
            }
            
            // Remember the path against the actual base path name (probably its own)
            base_path_to_subpaths[base_path_name].push_back(path);
        } else {
            // The graph doesn't have this exact path; does it have any subregions of a full path with this name?
            // If so, remember and use those.
            for_each_subpath_of(graph, sequence_name, [&](const path_handle_t& match) {
                // We know this can't be an exact match, since we already checked for one. It must be a subrange.
                // We found a subpath we're looking for.
                base_path_to_subpaths[sequence_name].push_back(match);
                // Keep looking for more.
                return true;
            });
            if (!base_path_to_subpaths.count(sequence_name)) {
                // We didn't find any subpaths for this path as a base path either.
                cerr << "error:[vg::get_sequence_dictionary] Graph does not have the entirety or any pieces of a path named " << sequence_name;
                if (filename) {
                    // Report the source file.
                    cerr << " which was indicated in " << *filename;
                }
                cerr << endl;
                exit(1);
            }
            // The length may still be missing.
        } 

        input_names.push_back(sequence_name);
        if (length != -1) {
            input_lengths[sequence_name] = length;
        }
        if (!sequence_md5_sum.empty()) {
            input_md5_sums[sequence_name] = sequence_md5_sum;
        }
    };
    
    
    if (!filename.empty()) {
        // TODO: As of right now HTSLib doesn't really let you iterate the sequence dictionary when you use its parser. So we use our own parser.
        get_input_file(filename, [&](istream& in) {
            for (std::string line; std::getline(in, line);) {
                // Each line will produce a sequence name and a handle
                std::string sequence_name = "";
                int64_t length = -1;
                std::string sequence_md5_sum = "";
                bool missing_length = false;
            
                // Trim leading and trailing whitespace
                line.erase(line.begin(), find_if(line.begin(), line.end(), [](char ch) {return !isspace(ch);}));
                line.erase(find_if(line.rbegin(), line.rend(), [](char ch) {return !isspace(ch);}).base(), line.end());
            
                if (line.empty()) {
                    // Unless it is empty
                    continue;
                }
            
                // See if each line starts with @SQ and we have to parse it, or @HD and we have to drop it, or if we have to handle it as a name.
                if (starts_with(line, "@SQ")) {
                    // If it is SAM, split on tabs
                    auto parts = split_delims(line, "\t");
                                        
                    for (size_t i = 1; i < parts.size(); i++) {
                        if (starts_with(parts[i], "SN:")) {
                            // The rest of this field is the name
                            sequence_name = parts[i].substr(3);
                        } else if (starts_with(parts[i], "LN:")) {
                            // The rest of this field is a length number
                            length = stoll(parts[i].substr(3));
                        } else if (starts_with(parts[i], "M5:")) {
                            // The rest of this field is an MD5 sum
                            sequence_md5_sum = parts[i].substr(3);
                        }
                    }
                                        
                } else if (starts_with(line, "@HD")) {
                    // SAM header line also found in dict files. Drop it.
                    // TODO: Hope nobody named a sequence "@HD"-something
                    continue;
                } else {
                    // Get the name from the line and the sequence from the graph
                    vector<string> toks = split_delims(line, "\t");
                    sequence_name = toks[0];
                    if (toks.size() > 1) {
                        length = std::stol(toks[1]);
                    } else {
                        missing_length = true;
                    }
                }

                if (sequence_name == "") {
                    cerr << "error:[vg::get_sequence_dictionary] No sequence name for line " << line << endl;
                    exit(1);
                }

                if (!missing_length && length < 0) {
                    cerr << "error:[vg::get_sequence_dictionary] Unacceptable sequence length " << length << " for sequence " << sequence_name << endl;
                    exit(1);
                }
                
                // Now record that we want the sequence.
                handle_sequence(sequence_name, length, sequence_md5_sum, &filename); 
            }
        });
        
        if (input_names.empty()) {
            // There were no entries in the file
            cerr << "error:[vg::get_sequence_dictionary] No sequence dictionary available in file: " << filename << endl;
            exit(1);
        }
    } 
    
    for (auto& name : path_names) {
        // Supplement with any names that were directly provided
        handle_sequence(name, -1, "", nullptr);
    }
    
    if (input_names.empty()) {
        // We got no paths in so we need to guess them.
        // We will deduplicate their base names, without subpath info.
        unordered_set<string> base_names;

        // We will also track the distinct reference samples and complain if
        // there are several, because people don't usually want that.
        std::unordered_set<std::string> sample_names_in_use;

        // A graph reference cover (GrefCover) adds paths of its own: a gref_ copy of each
        // reference path, with the same sequence, and fragments over the sequence off it.  They are
        // not something to guess as a target.  The copy would compete with the path it was copied
        // from, so reads would be split between the two, and the fragments are not contigs anyone
        // asked to align to.  So a guess passes over them, unless they are all there is.  A gref_
        // sample named in reference_samples is selected like any other.
        bool skip_gref = reference_samples.empty();
        bool skipped_gref = false;

        // When we find a path or subpath we want, we will keep it.
        auto keep_path_or_subpath = [&](const path_handle_t& path) {
            if (!reference_samples.empty()) {
                if (!reference_samples.count(graph.get_sample_name(path))) {
                    // This is not on any acceptable reference, so skip it.
                    return;
                }
            } else if (skip_gref && GrefCover::is_gref_derived(graph.get_path_name(path))) {
                skipped_gref = true;
                return;
            }
            // Count the path's sample as a reference assembly in use.  A gref cover's assemblies are
            // those of its copies of reference paths.  Its fragments are left out unless
            // reference_samples names their sample, since one the cover could not trace back to a
            // reference path is named for the haplotype it came from.
            if (!reference_samples.empty() || !GrefCover::is_gref_fragment(graph.get_path_name(path))) {
                sample_names_in_use.insert(graph.get_sample_name(path));
            }

            string base_name = get_path_base_name(graph, path);
            if (!base_names.count(base_name)) {
                // This is the first time we have seen something on this path.
                // Remember it and any length we have right now.
                // TODO: Max into the length map right away.
                input_names.push_back(base_name);
                if (graph.get_subrange(path) == PathMetadata::NO_SUBRANGE) {
                    // This is a full path so we can determine base length now.
                    input_lengths.emplace(base_name, graph.get_path_length(path));
                } 
                // And remember we are using it.
                base_names.insert(base_name);
            }
            // Remember this path as belonging to the right base name.
            base_path_to_subpaths[base_name].push_back(path);
        };
        
        // First look for reference sense paths and their subpaths
        graph.for_each_path_of_sense(PathSense::REFERENCE, keep_path_or_subpath);

        if (sample_names_in_use.size() < reference_samples.size()) {
            for (auto& name : reference_samples) {
                if (!sample_names_in_use.count(name)) {
                    // TODO: We should learn to promote whole haplotype-sense samples on the fly. For now error out.
                    cerr << "error:[vg::get_sequence_dictionary] Requested reference assembly " << name << " is not a reference assembly in the graph." << endl;
                    exit(1);
                }
            }
        }

        auto keep_generic_path = [&](const path_handle_t& path) {
            if (Paths::is_alt(graph.get_path_name(path))) {
                // Skip this path because it is a stored allele.
                return;
            }
            // Otherwise, keep it.
            keep_path_or_subpath(path);
        };
        
        if (input_names.empty()) {
            // If none of those exist, try generic sense paths and their subpaths
            graph.for_each_path_of_sense(PathSense::GENERIC, keep_generic_path);
            if (!input_names.empty()) {
                #pragma omp critical (cerr)
                cerr << "warning:[vg::get_sequence_dictionary] No reference-sense paths available in the graph; falling back to generic paths." << endl;
            }
        }

        if (input_names.empty() && skipped_gref) {
            // Nothing but a gref cover is left, so take all its reference-sense and generic paths.
            // A cover of a generic path is generic, except for the fragments it could not trace back
            // to that path.  Those take PanSN names from the haplotypes they came from, so they are
            // reference-sense.
            skip_gref = false;
            graph.for_each_path_of_sense(PathSense::REFERENCE, keep_path_or_subpath);
            graph.for_each_path_of_sense(PathSense::GENERIC, keep_generic_path);
        }

        if (sample_names_in_use.size() > 1 && reference_samples.empty()) {
            // We auto-detected multiple references. Warn the user that they probably don't want this.
            #pragma omp critical (cerr)
            {
                std::cerr << "warning:[vg::get_sequence_dictionary] Using multiple target reference assemblies (";
                for (auto it = sample_names_in_use.begin(); it != sample_names_in_use.end(); ++it) {
                    if (it != sample_names_in_use.begin()) {
                        std::cerr << ", ";
                    }
                    std::cerr << *it;
                }
                std::cerr << "). Most tools that read SAM/BAM/CRAM will not support this. Consider providing a reference path list or dictionary, or reference sample name." << std::endl;
            }
        }
        
        if (input_names.empty()) {
            // No non-alt generic paths either
            cerr << "error:[vg::get_sequence_dictionary] No reference or non-alt-allele generic paths available in the graph!" << endl;
            exit(1);
        }
    }
    
    // We fill in the "dictionary" (which is what SAM calls it; it's not a
    // mapping for us).
    // 
    // We will store the path length (from the graph) along with the base path
    // length (from the user if specified, from paths otherwise).
    SequenceDictionary dictionary;

    for (const std::string& base_name : input_names) {
        // For every base path name we have stuff on
        // See if we have a length
        auto length_it = input_lengths.find(base_name);
        // See if we have a hash
        auto hash_it = input_md5_sums.find(base_name);
        
        if (length_it == input_lengths.end()) {
            // We need the overall length of this base path still.
            
            // Initialize length to -1
            length_it = input_lengths.emplace_hint(length_it, base_name, -1);

            for_each_subpath_of(graph, base_name, [&](const path_handle_t& path) {
                // Scan it and all its subpaths
                subrange_t subrange = graph.get_subrange(path);
                if (subrange == PathMetadata::NO_SUBRANGE) {
                    // Full path, use its length.
                    // TODO: probably we should have seen the full path's length by now if it existed.
                    length_it->second = graph.get_path_length(path);
                } else {
                    // Subpath, work out where it ends and max it in
                    auto end_offset = subrange.second;
                    if (end_offset == PathMetadata::NO_END_POSITION) {
                        // If there was a stored end we would just trust it, but without it we have to compute it.
                        end_offset = subrange.first + graph.get_path_length(path);
                    }
                    // Max the end offset in against all the end offsets we have seen so far.
                    length_it->second = std::max(length_it->second, (int64_t) end_offset);
                }
                // Keep going
                return true;
            });
        }

        // Now we have the length, so we can fill in the dictionary.
        for (auto& path : base_path_to_subpaths[base_name]) {
            // For every subpath we found on the base path (possibly just
            // itself), remember the subpath, the subpath's length, and the
            // base path's length
            
            dictionary.emplace_back();
            SequenceDictionaryEntry& entry = dictionary.back();
            entry.path_handle = path;
            entry.path_name = graph.get_path_name(path);
            entry.base_path_name = base_name;
            entry.path_length = graph.get_path_length(path);
            entry.base_path_length = (size_t)length_it->second;
            if (hash_it != input_md5_sums.end()) {
                // We also know a hash, so send it along.
                entry.base_md5_sum = hash_it->second;
            }
        }
    }

    return dictionary;
}

// Give the footer length for rewriting BGZF EOF markers.
const size_t HTSWriter::BGZF_FOOTER_LENGTH = 28;

const size_t HTSWriter::HTSLIB_CRAM_THREADS = 8;

HTSWriter::HTSWriter(const string& filename, const string& format,
    const SequenceDictionary& sequence_dictionary,
    const unordered_map<string, size_t>& subpath_to_index,
    size_t max_threads) :
    out_file(filename == "-" ? nullptr : new ofstream(filename)),
    multiplexer(out_file.get() != nullptr ? *out_file : cout, format == "CRAM" ? 1 : max_threads),
    format(format), sequence_dictionary(sequence_dictionary), subpath_to_index(subpath_to_index),
    backing_files(format == "CRAM" ? 1 : max_threads, nullptr), sam_files(format == "CRAM" ? 1 : max_threads, nullptr),
    atomic_header(nullptr), sam_header(), header_mutex(), output_is_bgzf(format == "BAM"),
    hts_mode() {
    
    // We can't work with no streams to multiplex, because we need to be able
    // to write BGZF EOF blocks through the multiplexer at destruction.
    assert(max_threads > 0);
    
    if (out_file.get() != nullptr && !*out_file) {
        // Make sure we opened a file if we aren't writing to standard output
        cerr << "[vg::HTSWriter] failed to open " << filename << " for writing" << endl;
        exit(1);
    }
    
    // Make sure we have an HTS format
    assert(format == "SAM" || format == "BAM" || format == "CRAM");
    
    // Compute the file mode to send to HTSlib depending on output format
    char out_mode[5];
    string out_format = "";
    strcpy(out_mode, "w");
    if (format == "BAM") {
        out_format = "b";
    } else if (format == "CRAM") {
        out_format = "c";
    } else {
        // Must be SAM
        out_format = "";
    }
    strcat(out_mode, out_format.c_str());
    int compress_level = 9; // TODO: support other compression levels
    if (compress_level >= 0) {
        char tmp[2];
        tmp[0] = compress_level + '0'; tmp[1] = '\0';
        strcat(out_mode, tmp);
    }
    // Save to a C++ string that we will use later.
    hts_mode = out_mode;

    crash_unless(!this->subpath_to_index.empty() || this->sequence_dictionary.empty());
    
    // Each thread will lazily open its samFile*, once it has a header ready
}

HTSWriter::~HTSWriter() {
    // Note that the destructor runs in only one thread, and only when
    // destruction is safe. No need to lock the header.
    if (atomic_header.load() != nullptr) {
        // Delete the header
        bam_hdr_destroy(atomic_header.load());
    }
    
    for (size_t thread_number = 0; thread_number < sam_files.size(); thread_number++) {
        // For each thread, find its samFile*
        auto& sam_file = sam_files.at(thread_number);
    
        if (sam_file != nullptr) {
            // Close out all the open samFile*s and flush their data before the
            // multiplexer destructs
            sam_close(sam_file);
            
            if (output_is_bgzf) {
                // Discard all the BGZF EOF marker blocks
                multiplexer.discard_bytes(thread_number, BGZF_FOOTER_LENGTH);
                
                // Put a barrier so subsequent writes come later.
                multiplexer.register_barrier(thread_number);
            }
        }
    }
    
    if (output_is_bgzf) {
        // Now put one BGZF EOF marker in thread 0's stream.
        // It will be the last thing, after all the barriers, and close the file.
        vg::io::finish(multiplexer.get_thread_stream(0), true);
    }
    
}

bam_hdr_t* HTSWriter::ensure_header(const string& read_group,
                                    const string& sample_name,
                                    size_t thread_number) {
    if (format == "CRAM") {
        // For CRAM we actually serialize all writes since we can't interleave
        // chunks.
        thread_number = 0;
    }

    bam_hdr_t* header = atomic_header.load();
    if (header == nullptr) {
        // The header does not exist.
        
        // Lock the header mutex so we have exclusive control of the header
        lock_guard<mutex> header_lock(header_mutex);
        
        // Load into the enclosing scope header. Don't shadow, because the
        // enclosing scope variable is what will get returned.
        header = atomic_header.load();
        if (header == nullptr) {
            // It is our turn to make the header.
        
            // Sniff out the read group and sample, and map from RG to sample
            map<string, string> rg_sample;
            if (!read_group.empty() && !sample_name.empty()) {
                // We have a sample and a read group
                rg_sample[read_group] = sample_name;
            }
            
            // Make the header
            header = hts_string_header(sam_header, sequence_dictionary, rg_sample);
            
            // Initialize the SAM file for this thread and actually keep the header
            // we write, since we are the first thread.
            initialize_sam_file(header, thread_number, true);
            
            // Save back to the atomic only after the header has been written and
            // it is safe for other threads to use it.
            atomic_header.store(header);
            
            // We made the header and the SAM file.
            return header;
        }
    }
    
    // Otherwise, someone else beat us to creating the header.
    // Header is ready. We just need to create the samFile* for this thread with it if it doesn't exist.
    
    if (sam_files[thread_number] == nullptr) {
        // The header has been created and written, but hasn't been used to
        // initialize our samFile* yet.
        //
        // This will never happen for CRAM since when we make the header we
        // initialize a SAM file, and in CRAM mode we only have one.
        initialize_sam_file(header, thread_number);
    }
    
    return header;
}


void HTSWriter::save_records(bam_hdr_t* header, vector<bam1_t*>& records, size_t thread_number) {
    // We need a header and an extant samFile*
    assert(header != nullptr);

    if (format == "CRAM") {
        // For CRAM we actually serialize all writes since we can't interleave
        // chunks.
        thread_number = 0;
        header_mutex.lock();
    }
    
    for (auto& b : records) {
        // Emit each record
        int sam_write_error = sam_write1(sam_files[thread_number], header, b);
        if (sam_write_error < 0) {
            cerr << "[vg::HTSWriter] error: writing to output file failed with sam_write1 error code " << sam_write_error << endl;
            if (format == "CRAM") {
                header_mutex.unlock();
            }
            exit(1);
        }
    }
    
    for (auto& b : records) {
        // Deallocate all the records
        bam_destroy1(b);
    }
    
    if (multiplexer.want_breakpoint(thread_number)) {
        // We have written enough that we ought to give the multiplexer a chance to multiplex soon.
        if (format == "CRAM") {
            // We're serializing writes, so we can breakpoint whenever we want.
            multiplexer.register_breakpoint(thread_number);
        } else {
            // There's no way to do this without closing and re-opening the HTS file.
            // So just tear down and reamke the samFile* for this thread.
            initialize_sam_file(header, thread_number);
        }
    }

    if (format == "CRAM") {
        header_mutex.unlock();
    }
}

void HTSWriter::initialize_sam_file(bam_hdr_t* header, size_t thread_number, bool keep_header) {
    // Assumed to already hold the necessary locks, and have thread_number
    // already set to the one thread in CRAM mode.

    if (sam_files[thread_number] != nullptr) {
        // A samFile* has been created already. Clear it out.
        // Closing the samFile* flushes and destroys the BGZF (if any) and
        // hFILE* backing it.
        sam_close(sam_files[thread_number]);
        
        if (output_is_bgzf) {
            // Now we know there's a closing empty BGZF block that htslib puts to
            // mark EOF. We don't want that in the middle of our stream because it
            // is weird and we aren't actually at EOF.
            // We know how long it is, so we will trim it off.
            multiplexer.discard_bytes(thread_number, BGZF_FOOTER_LENGTH);
        }
        
        // Now place a breakpoint right where we were before that empty block.
        multiplexer.register_breakpoint(thread_number);
    }
    
    // Create a new samFile* for this thread
    // hts_mode was filled in when the header was.
    // hts_hopen demands a filename, but appears to just store it, and
    // doesn't document how required it it.
    backing_files[thread_number] = vg::io::hfile_wrap(multiplexer.get_thread_stream(thread_number));
    sam_files[thread_number] = hts_hopen(backing_files[thread_number], "-", hts_mode.c_str());
    
    if (sam_files[thread_number] == nullptr) {
        // We couldn't open the output samFile*
        cerr << "[vg::HTSWriter] failed to open internal stream for writing " << format << " output" << endl;
        exit(1);
    }

    if (format == "CRAM") {
        // We're using serialized writes, and we want to keep CRAM compression
        // off those threads. Use htslib's threading to add more compression
        // threads. TODO: Why not just always use htslib's compression
        // threading? TODO: Figure out how many we should have based on how
        // many writer threads we were set up with and how many of them we
        // expect each compression thread to be able to handle.
        hts_set_threads(sam_files[thread_number], HTSLIB_CRAM_THREADS); 
    }
    
    // Write the header again, which is the only way to re-initialize htslib's internals.
    // Remember that sam_hdr_write flushes the BGZF to the hFILE*, but does not flush the hFILE*.
    if (sam_hdr_write(sam_files[thread_number], header) != 0) {
        cerr << "[vg::HTSWriter] error: failed to write the SAM header" << endl;
        exit(1);
    }
    
    // Now flush it out of the hFILE* buffer into the backing C++ stream
    if (hflush(backing_files[thread_number]) != 0) {
        cerr << "[vg::HTSWriter] error: failed to flush the SAM header" << endl;
        exit(1);
    }
    
    if (keep_header) {
        // We are the first thread to write a header, so we actually want it.
        // Place a barrier which is also a breakpoint, so all subsequent writes come later.
        multiplexer.register_barrier(thread_number);
    } else {
        // Discard the header so it won't be in the resulting file again
        multiplexer.discard_to_breakpoint(thread_number);
    }
}

HTSAlignmentEmitter::HTSAlignmentEmitter(const string& filename, const string& format,
                                         const SequenceDictionary& sequence_dictionary,
                                         const unordered_map<string, size_t>& subpath_to_index,
                                         size_t max_threads)
    : HTSWriter(filename, format, sequence_dictionary, subpath_to_index, max_threads)
{
    // nothing else to do
}

void HTSAlignmentEmitter::convert_alignment(const Alignment& aln, vector<pair<int, char>>& cigar, bool& pos_rev, int64_t& pos, string& path_name) const {
    
    // We assume the position is available in refpos(0)
    assert(aln.refpos_size() == 1);
    path_name = aln.refpos(0).name();
    size_t path_len = 0;
    if (path_name != "") {
        path_len = sequence_dictionary[subpath_to_index.at(path_name)].path_length;
    }
    // Extract the position so that it could be adjusted by cigar_against_path if we decided to supperss softclips. Which we don't.
    // TODO: Separate out softclip suppression.
    pos = aln.refpos(0).offset();
    pos_rev = aln.refpos(0).is_reverse();
    cigar = cigar_against_path(aln, pos_rev, pos, path_len, 0);

    // Resolve subpath naming / offset
    subrange_t subrange;
    path_name = Paths::strip_subrange(path_name, &subrange);
    if (subrange != PathMetadata::NO_SUBRANGE) {
        pos += subrange.first;
    }
}

void HTSAlignmentEmitter::convert_unpaired(Alignment& aln, bam_hdr_t* header, vector<bam1_t*>& dest) {

    // Look up the stuff we need from the Alignment to express it in BAM.
    vector<pair<int, char>> cigar;
    bool pos_rev;
    int64_t pos;
    string path_name;
    convert_alignment(aln, cigar, pos_rev, pos, path_name);
    
    bam1_t* bam;
    if (has_annotation(aln, "mate_info")) {
        // this is a supplementary alignment from a pair
        string mate_path_name;
        int32_t mate_pos;
        bool mate_pos_rev;
        bool mate_read_1;
        tie(mate_path_name, mate_pos, mate_pos_rev, mate_read_1) = parse_mate_info(get_annotation<string>(aln, "mate_info"));
        auto mate_rpos = (mate_read_1 ? aln.mutable_fragment_prev() : aln.mutable_fragment_next())->add_refpos();
        mate_rpos->set_name(mate_path_name);
        mate_rpos->set_offset(mate_pos);
        mate_rpos->set_is_reverse(mate_pos_rev);
        bam = alignment_to_bam(header,
                               aln,
                               path_name,
                               pos,
                               pos_rev,
                               cigar,
                               mate_path_name,
                               mate_pos,
                               mate_pos_rev,
                               0,
                               0);
    }
    else {
        bam = alignment_to_bam(header,
                               aln,
                               path_name,
                               pos,
                               pos_rev,
                               cigar);
    }

    dest.emplace_back(bam);
}

void HTSAlignmentEmitter::convert_paired(Alignment& aln1, Alignment& aln2, bam_hdr_t* header, int64_t tlen_limit,
                                         vector<bam1_t*>& dest) {
    // Look up the stuff we need from the Alignment to express it in BAM.
    
    
    vector<pair<int, char>> cigar1, cigar2;
    bool pos_rev1, pos_rev2;
    int64_t pos1, pos2;
    string path_name1, path_name2;
    convert_alignment(aln1, cigar1, pos_rev1, pos1, path_name1);
    convert_alignment(aln2, cigar2, pos_rev2, pos2, path_name2);
    
    // Determine the TLEN for each read.
    pair<int32_t, int32_t> tlens{0, 0};
    if (!path_name1.empty() && path_name1 == path_name2
        && aln1.path().mapping_size() && aln2.path().mapping_size()) {
        tlens = compute_template_lengths(pos1, cigar1, pos2, cigar2);
    }
        
    dest.emplace_back(alignment_to_bam(header,
                                       aln1,
                                       path_name1,
                                       pos1,
                                       pos_rev1,
                                       cigar1,
                                       path_name2,
                                       pos2,
                                       pos_rev2,
                                       tlens.first,
                                       tlen_limit));
    dest.emplace_back(alignment_to_bam(header,
                                       aln2,
                                       path_name2,
                                       pos2,
                                       pos_rev2,
                                       cigar2,
                                       path_name1,
                                       pos1,
                                       pos_rev1,
                                       tlens.second,
                                       tlen_limit));
    
}

void HTSAlignmentEmitter::emit_singles(vector<Alignment>&& aln_batch) {
    if (aln_batch.empty()) {
        // Nothing to do
        return;
    }
    
    // Work out what thread we are
    size_t thread_number = omp_get_thread_num();
    
    // Make sure header exists
    bam_hdr_t* header = ensure_header(aln_batch.front().read_group(),
                                      aln_batch.front().sample_name(), thread_number);
    assert(header != nullptr);
    
    vector<bam1_t*> records;
    records.reserve(aln_batch.size());
    
    for (auto& aln : aln_batch) {
        // Convert each alignment to HTS format
        convert_unpaired(aln, header, records);
    }
    
    // Save to the stream for this thread.
    save_records(header, records, thread_number);
}

void HTSAlignmentEmitter::emit_mapped_singles(vector<vector<Alignment>>&& alns_batch) {
    // Count the total alignments to do
    size_t count = 0;
    // And find an alignment to base the header on
    Alignment* sniff = nullptr;
    for (auto& alns : alns_batch) {
        count += alns.size();
        if (!alns.empty() && sniff == nullptr) {
            sniff = &alns.front();
        }
    }
    
    if (count == 0) {
        // Nothing to do
        return;
    }
    
    // Work out what thread we are
    size_t thread_number = omp_get_thread_num();
    
    // Make sure header exists
    assert(sniff != nullptr);
    bam_hdr_t* header = ensure_header(sniff->read_group(), sniff->sample_name(),
                                      thread_number);
    assert(header != nullptr);
    
    vector<bam1_t*> records;
    records.reserve(count);
    
    for (auto& alns : alns_batch) {
        for (auto& aln : alns) {
            // Convert each alignment to HTS format
            convert_unpaired(aln, header, records);
        }
    }
    
    // Save to the stream for this thread.
    save_records(header, records, thread_number);

}


void emit_paired_group(AlignmentEmitter& emitter,
    vector<pair<vector<Alignment>, vector<Alignment>>>&& alternatives, int64_t tlen_limit) {
    if (auto* hts = dynamic_cast<HTSAlignmentEmitter*>(&emitter)) {
        hts->emit_paired_group(std::move(alternatives), tlen_limit);
    } else {
        vector<Alignment> records;
        for (auto& pair : alternatives) {
            assert(!pair.first.empty() && !pair.second.empty());
            records.emplace_back(std::move(pair.first.front()));
            records.emplace_back(std::move(pair.second.front()));
            for (size_t i = 1; i < pair.first.size(); ++i) records.emplace_back(std::move(pair.first[i]));
            for (size_t i = 1; i < pair.second.size(); ++i) records.emplace_back(std::move(pair.second[i]));
        }
        emitter.emit_singles(std::move(records));
    }
}

void HTSAlignmentEmitter::emit_paired_group(
    vector<pair<vector<Alignment>, vector<Alignment>>>&& alternatives, int64_t tlen_limit) {
    if (alternatives.empty()) return;
    const size_t thread_number = omp_get_thread_num();
    const auto& first = alternatives.front().first.front();
    bam_hdr_t* header = ensure_header(first.read_group(), first.sample_name(), thread_number);
    vector<bam1_t*> records;
    for (auto& pair : alternatives) {
        assert(!pair.first.empty() && !pair.second.empty());
        const size_t begin = records.size();
        convert_paired(pair.first.front(), pair.second.front(), header, tlen_limit, records);
        // TLEN is undefined when a mate is unmapped or the reference names differ.
        if (records[begin]->core.tid != records[begin + 1]->core.tid
            || (records[begin]->core.flag & BAM_FUNMAP) || (records[begin + 1]->core.flag & BAM_FUNMAP)) {
            records[begin]->core.isize = records[begin + 1]->core.isize = 0;
        }
        for (size_t i = 1; i < pair.first.size(); ++i) convert_unpaired(pair.first[i], header, records);
        for (size_t i = 1; i < pair.second.size(); ++i) convert_unpaired(pair.second[i], header, records);
        // Pair compatibility was determined by the caller, including inward-facing
        // orientation. Do not replace it with the older distance-only heuristic.
        const bool proper = get_annotation<bool>(pair.first.front(), "proper_pair");
        for (size_t i = begin; i < records.size(); ++i) {
            if (proper) records[i]->core.flag |= BAM_FPROPER_PAIR;
            else records[i]->core.flag &= ~BAM_FPROPER_PAIR;
        }
    }
    save_records(header, records, thread_number);
}

void HTSAlignmentEmitter::emit_pairs(vector<Alignment>&& aln1_batch,
                                     vector<Alignment>&& aln2_batch,
                                     vector<int64_t>&& tlen_limit_batch) {
    assert(aln1_batch.size() == aln2_batch.size());
    assert(aln1_batch.size() == tlen_limit_batch.size());
    
    
    if (aln1_batch.empty()) {
        // Nothing to do
        return;
    }
    
    // Work out what thread we are
    size_t thread_number = omp_get_thread_num();
    
    // Make sure header exists
    bam_hdr_t* header = ensure_header(aln1_batch.front().read_group(),
                                      aln1_batch.front().sample_name(), thread_number);
    assert(header != nullptr);
    
    vector<bam1_t*> records;
    records.reserve(aln1_batch.size() * 2);
    
    for (size_t i = 0; i < aln1_batch.size(); i++) {
        // Convert each alignment pair to HTS format
        convert_paired(aln1_batch[i], aln2_batch[i], header, tlen_limit_batch[i], records);
    }
    
    // Save to the stream for this thread.
    save_records(header, records, thread_number);
}
    
    
void HTSAlignmentEmitter::emit_mapped_pairs(vector<vector<Alignment>>&& alns1_batch, 
                                            vector<vector<Alignment>>&& alns2_batch,
                                            vector<int64_t>&& tlen_limit_batch) {
                                            
    assert(alns1_batch.size() == alns2_batch.size());
    assert(alns1_batch.size() == tlen_limit_batch.size());
    
    // Count the total alignments to do
    size_t count = 0;
    // And find an alignment to base the header on
    Alignment* sniff = nullptr;
    for (size_t i = 0; i < alns1_batch.size(); i++) {
        // Go through all pairs
        
        // Make sure each end of the pair has the same number of mappings
        assert(alns1_batch[i].size() == alns2_batch[i].size());
        
        count += alns1_batch[i].size() * 2;
        if (!alns1_batch[i].empty() && sniff == nullptr) {
            sniff = &alns1_batch[i].front();
        }
    }
    
    if (count == 0) {
        // Nothing to do
        return;
    }
    
    // Work out what thread we are
    size_t thread_number = omp_get_thread_num();
    
    // Make sure header exists
    assert(sniff != nullptr);
    bam_hdr_t* header = ensure_header(sniff->read_group(), sniff->sample_name(),
                                      thread_number);
    assert(header != nullptr);
    
    vector<bam1_t*> records;
    records.reserve(count);
    
    for (size_t i = 0; i < alns1_batch.size(); i++) {
        for (size_t j = 0; j < alns1_batch[i].size(); j++) {
            // Convert each alignment pair to HTS format
            convert_paired(alns1_batch[i][j], alns2_batch[i][j], header, tlen_limit_batch[i], records);
        }
    }
    
    // Save to the stream for this thread.
    save_records(header, records, thread_number);
}

SplicedHTSAlignmentEmitter::SplicedHTSAlignmentEmitter(const string& filename, const string& format,
                                                       const SequenceDictionary& sequence_dictionary,
                                                       const unordered_map<string, size_t>& subpath_to_index,
                                                       const PathPositionHandleGraph& graph,
                                                       size_t max_threads) :
    HTSAlignmentEmitter(filename, format, sequence_dictionary, subpath_to_index, max_threads), graph(graph) {
    
    // nothing else to do
}

void SplicedHTSAlignmentEmitter::convert_alignment(const Alignment& aln, vector<pair<int, char>>& cigar,
                                                   bool& pos_rev, int64_t& pos, string& path_name) const {
    
    // We assume the position is available in refpos(0)
    assert(aln.refpos_size() == 1);
    path_name = aln.refpos(0).name();
    pos = aln.refpos(0).offset();
    pos_rev = aln.refpos(0).is_reverse();
    
    // Convert to a cigar with spliced deletions
    cigar = spliced_cigar_against_path(aln, graph, path_name, pos, pos_rev, min_splice_length);
}

}
