#include "staged_site_emitter.hpp"

#include <iostream>
#include <sstream>
#include <utility>

#include "limit_counts.hpp"
#include "symbolic_allele.hpp"

/** \file
 * Implements the writer of the records of a staged site.
 */

namespace vg::multipass {

/// The header line of INFO/OP.
static const char* const OP_HEADER_LINE =
    "##INFO=<ID=OP,Number=0,Type=Flag,Description=\"Off-panel variant (--off-panel): "
    "the ALT is a change recurring in the reads that no walk of the graph spells, "
    "called at an edit site. Its ID starts with op\">";

/// The header line of INFO/AS.
static const char* const AS_HEADER_LINE =
    "##INFO=<ID=AS,Number=0,Type=Flag,Description=\"Assembled allele (--assemble-alleles): the "
    "called genotype of the record's snarl, or of a snarl in its run of flat records, has an "
    "allele assembled from the reads of one called haplotype. Its AT is the walk the strand is "
    "called as, whose bases the allele changes.\">";

/// The header line of INFO/FB.
static const char* const FB_HEADER_LINE =
    "##INFO=<ID=FB,Number=A,Type=Integer,Description=\"Fill bases (--assemble-alleles), on a "
    "record with AS: for each ALT, the number of the bases of the ALT allele string, its anchor "
    "base included for an indel, that are kept bases: bases a rebuilt allele keeps from what the "
    "strand was called as before, where no assembled contig is placed. The largest over the "
    "strands that carry the ALT; 0 where none are, and . where the ALT's bases cannot be placed "
    "on the rebuilt allele. The exact stretches are in the --marks-out file\">";

/// The header line of INFO/CR.
static const char* const CR_HEADER_LINE =
    "##INFO=<ID=CR,Number=0,Type=Flag,Description=\"Read consensus (--read-consensus): the "
    "called genotype of the record's snarl has an allele that is the consensus of the reads "
    "spanning the snarl. Its AT is the walk the strand is called as, whose bases the allele "
    "changes, or the snarl's two bound nodes alone where the allele is given as its bases. The "
    "record's site can be a run of neighbouring snarls of one chain made one site, which is "
    "named by the run's two outer bound nodes. On a flat record (INFO/FL), the called "
    "genotype of a top-level snarl of the record's run, or of a snarl nested in one, has such "
    "an allele\">";

StagedSiteEmitter::StagedSiteEmitter(const Parts& parts) :
    SiteEmitter(parts.output),
    graph(parts.graph),
    sites(parts.sites),
    genotyper(parts.genotyper),
    splicer(parts.splicer),
    linker(parts.linker),
    phase_table(parts.phase_table),
    read_strands(parts.read_strands),
    rendered_sites(parts.rendered_sites),
    flat_records(parts.flat_records),
    block_records(parts.block_records),
    assembly_marks(parts.assembly_marks),
    sample_name(parts.sample_name) {
    // Nothing to do
}

void StagedSiteEmitter::add_header_lines(bool off_panel) {
    if (options.emit_phasing) {
        // FORMAT/PS is the VCF phase set, which phasing tools read. It is unrelated to INFO/PS,
        // vg's parent-snarl field; the two are in different namespaces, so both are legal, and
        // their descriptions say which is which.
        output.add_format_line(
            "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set: the phase of a "
            "genotype is comparable only with others carrying the same PS. One phase set per "
            "chain, so blocks are chromosome-scale -- much longer than a read-based phaser "
            "gives, because the phase comes from the haplotype panel rather than from reads "
            "spanning consecutive sites. Not the INFO/PS emitted under -A, which is a parent "
            "snarl pointer\">");
    }
    if (off_panel) {
        output.add_info_line(OP_HEADER_LINE);
    }
    if (options.consensus_alleles) {
        output.add_info_line(CR_HEADER_LINE);
    }
    if (options.assembled_alleles) {
        output.add_info_line(AS_HEADER_LINE);
        output.add_info_line(FB_HEADER_LINE);
    }
}

RecordRenderer::WrittenAlleles StagedSiteEmitter::write_site(StagedSite& site,
                                                             const vector<int>& genotype) {
    // A parent spells its children's chosen alleles.
    if (AlleleSplicer::SplicedAlleles spliced; splicer.splice(site, spliced)) {
        site.spliced = std::move(spliced);
    }
    // The alleles the record spells, and their step sequences.
    const vector<Traversal>& spelled = site.spliced ? site.spliced->travs : site.alleles.walks;
    AlleleSequences own_steps;
    if (!site.spliced) {
        own_steps = site.alleles.all_step_sequences(graph);
    }
    const AlleleSequences& steps = site.spliced ? site.spliced->sequences : own_steps;
    // Whether the called genotype has an allele built from the reads, or assembled from the reads
    // of a strand: here, or, for a site written as flat records, at a site nested in it.
    bool consensus_called = false;
    bool assembled_called = false;
    auto note = [&](const StagedSite& at, const vector<int>& called) {
        for (const int allele : called) {
            consensus_called = consensus_called || at.is_consensus_allele(allele);
            assembled_called = assembled_called || at.is_assembled_allele(allele);
        }
    };
    note(site, genotype);
    if (site.flat) {
        splicer.for_each_under(site.record_key, [&](const StagedSite& at) {
            note(at, linker.chosen_genotype(at));
        });
    }
    consensus_called = consensus_called && options.consensus_alleles;
    assembled_called = assembled_called && options.assembled_alleles;
    RecordRenderer::WrittenAlleles written;
    const SiteEmitter::Outcome outcome = emit(
        graph,
        CalledSite{
            .start = sites.get_site_start(site.net),
            .end = sites.get_site_end(site.net),
            .ref_path_name = site.reference.path_name,
            .ref_offset = site.reference.offset,
            .genotype = genotype,
            .ref_trav_idx = site.alleles.ref_allele,
            .traversal_count = site.alleles.walks.size(),
            .ploidy = site.ploidy,
            .id = &site.id,
        },
        [&](size_t allele) {
            return make_pair(allele_sequence(graph, spelled[allele], own_sequences(&steps, allele)),
                             visits_of(graph, site.alleles.walks[allele]));
        },
        // A written allele's scored allele is its traversal, since the site's walks are the ones
        // it was scored with, in order. Two alleles can share a walk when one has step sequences,
        // so they are told apart by index rather than by walk.
        [&](const vector<int>& allele_traversals, const vector<int>& vcf_genotype,
            vcflib::Variant& record) {
            written = {allele_traversals, vcf_genotype};
            genotyper.write_vcf_fields(allele_traversals, vcf_genotype, *site.score, sample_name,
                                          record);
            if (sites.is_edit(site.net)) {
                record.infoFlags["OP"] = true;
            }
            if (consensus_called) {
                record.infoFlags["CR"] = true;
            }
            if (assembled_called) {
                record.infoFlags["AS"] = true;
            }
        });
    site.spliced.reset();
    site.flat.reset();
    return outcome == SiteEmitter::Outcome::Written ? written : RecordRenderer::WrittenAlleles();
}

bool StagedSiteEmitter::same_as_reference(const CalledSite& site, int trav) {
    return options.nested_calling
           && is_symbolically_reference(rendered_site(site), trav, site.ref_trav_idx);
}

int64_t StagedSiteEmitter::phase(const CalledSite& site, const vector<int>& genotype,
                                 const map<int, int>& trav_to_allele, string& gt) {
    return phase_record_genotype(rendered_site(site).record_key, genotype,
                                        trav_to_allele, gt);
}

int StagedSiteEmitter::write_blocks(const PathPositionHandleGraph& site_graph,
                                    const CalledSite& site, const SiteRecord& record) {
    const StagedSite& staged = rendered_site(site);
    if (staged.flat) {
        // The flat records stand in for the site's record.
        block_records.write_flat(
            site_graph, *staged.flat, output.sample_name(), output.translation(), record, gl_layout,
            [this, &staged](vcflib::Variant& line, size_t cut) {
                finish_moved_record(line);
                // The records at one POS are ordered by the run's ID and their index among the
                // run's records, whichever sites own them.
                const string order = staged.flat->run->id + "_" + std::to_string(cut);
                const bool added = output.add_variant(line, cut, false, &order);
                if (!added) {
                    // The writer refuses a line longer than it holds.
                    stringstream text;
                    text << line;
                    count_limit(Limit::vcf_line, 0, text.str().size(),
                                (size_t)SortedVCFWriter::max_vcf_line_length);
                    cerr << "Warning [vg call]: Skipping variant at " << line.sequenceName << ":"
                         << line.position << " with ID=" << line.id
                         << " because its line length of " << text.str().length()
                         << " exceeds vg's limit of " << SortedVCFWriter::max_vcf_line_length
                         << endl;
                }
                return added;
            },
            assembly_marks.fill_of_run(*staged.flat->run));
    }
    if (options.flatten_records && flat_records.withholds_lines(staged)) {
        // Under flat records a site whose lines are kept out has a line where its record has an
        // ALT, which is where some strand differs from the reference. A record with no ALT goes
        // to the writer hidden, as the site record of any other site does, so that the records
        // nested in it can name it.
        return record.variant.alt.empty() ? -1 : 1;
    }
    return -1;
}

bool StagedSiteEmitter::withholds_record(const CalledSite& site) {
    return flat_records.withholds_lines(rendered_site(site));
}

void StagedSiteEmitter::finish_record(const CalledSite& site, SiteRecord& record) {
    finish_moved_record(record.variant);
    assembly_marks.add_fill_field(rendered_site(site), record);
}

void StagedSiteEmitter::on_site_done(const CalledSite& site, bool has_line) {
    // The linkage model gets the site whether or not it has a line. A parent written as the
    // reference still has two alleles, which differ only inside its children, and the children
    // need them to know which strand carries the chain. In VCF allele numbering such a parent is
    // 0/0; only in traversal space is it heterozygous.
    if (!linker.enabled()) {
        return;
    }
    // The site was recorded when it was genotyped. What remains is whether a line was written.
    if (has_line) {
        linker.collector()->mark_emitted(rendered_site(site).record_key);
    }
}

const StagedSite& StagedSiteEmitter::rendered_site(const CalledSite& site) const {
    return *rendered_sites.at(record_key_of(*site.id));
}

bool StagedSiteEmitter::is_symbolically_reference(const StagedSite& site, int trav_idx,
                                                  int ref_trav_idx) const {
    // Only with nested calling.
    if (!options.nested_calling || ref_trav_idx < 0 || trav_idx < 0 ||
        ref_trav_idx >= (int)site.alleles.walks.size()
        || trav_idx >= (int)site.alleles.walks.size()) {
        return false;
    }
    // An allele that changes the sequences of its walk spells something the walk does not, so
    // sharing the reference's route does not make it the reference.
    if (!site.alleles.spelled_by_walk(trav_idx) || !site.alleles.spelled_by_walk(ref_trav_idx)) {
        return false;
    }
    return symbolically_equal(graph, site.alleles.walks[trav_idx], site.alleles.walks[ref_trav_idx],
                              site.children);
}

int64_t StagedSiteEmitter::phase_record_genotype(size_t record_key,
                                                 const vector<int>& site_genotype,
                                                 const map<int, int>& trav_to_allele,
                                                 string& gt) {
    if (!options.emit_phasing || !phase_table.has_rendered()) {
        return -1;
    }
    const LinkageCollector::PhaseCall* found = phase_table.rendered(record_key);
    if (found == nullptr) {
        return -1;
    }
    const LinkageCollector::PhaseCall& phase = *found;
    // The output graph's paths break where a record has no phase.
    auto unphased = [&]() {
        if (options.keep_unphased) {
            std::lock_guard<std::mutex> lock(unphased_mutex);
            unphased_records.insert(record_key);
        }
        return -1;
    };
    if (!orders_strands(phase, read_strands, splicer)) {
        return unphased();
    }
    if (!phased_gt(phase, site_genotype, trav_to_allele, gt)) {
        ++phase_declined;
        return unphased();
    }
    return (int64_t)phase.phase_set;
}

void StagedSiteEmitter::finish_moved_record(vcflib::Variant& record) {
    if (!linker.enabled()) {
        return;
    }
    // The record already carries the chosen genotype, since it was built from it.
    const auto& quality = linker.collector()->moved_quality();
    if (quality.empty()) {
        return;
    }
    // Keyed by the site's record key: the hash of the record's ID, or of the site's ID for a block
    // record.
    auto found = quality.find(record_key_of(block_site_name(record.id)));
    if (found != quality.end()
        && !ReadLikelihoodSnarlCaller::rewrite_quality_for_chosen_genotype(
               record, sample_name, found->second, options.min_confidence)) {
        ++quality_declined;
    }
}

void StagedSiteEmitter::report_declined() const {
    if (phase_declined.load() > 0 || quality_declined.load() > 0) {
        cerr << "[vg call] linkage: " << phase_declined.load()
             << " phases refused by the record they were rendered onto, and "
             << quality_declined.load() << " quality rewrites refused" << endl;
    }
}

}
