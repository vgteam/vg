#include "plegma_consensus.hpp"

#ifdef VG_PLEGMA
#include <cstdint>
#include <memory>

#include "plegma.h"
#endif

namespace vg {

using namespace std;

#ifdef VG_PLEGMA

bool have_plegma() {
    return true;
}

optional<string> plegma_consensus(const vector<const string*>& reads) {
    // plegma's buffers are kept from one call to the next, one set to a thread.
    struct ScratchFree {
        void operator()(plegma_scratch* scratch) const { plegma_scratch_free(scratch); }
    };
    thread_local unique_ptr<plegma_scratch, ScratchFree> scratch(plegma_scratch_create());

    plegma_options options;
    plegma_options_init(&options);
    // The reads are of one place, so pinning them to the consensus by seeds only costs time.
    options.pinned = 0;

    vector<const uint8_t*> sequences;
    vector<size_t> lengths;
    sequences.reserve(reads.size());
    lengths.reserve(reads.size());
    for (const string* read : reads) {
        sequences.push_back(reinterpret_cast<const uint8_t*>(read->data()));
        lengths.push_back(read->size());
    }
    plegma_result* result = plegma_consensus_with_scratch(
        scratch.get(), reads.size(), sequences.data(), lengths.data(), nullptr, nullptr, nullptr,
        &options);
    optional<string> consensus;
    if (plegma_result_parts(result) == 1) {
        size_t length = 0;
        const uint8_t* bases = plegma_result_sequence(result, 0, &length);
        consensus.emplace(reinterpret_cast<const char*>(bases), length);
    }
    plegma_result_free(result);
    return consensus;
}

#else

bool have_plegma() {
    return false;
}

optional<string> plegma_consensus(const vector<const string*>& /*reads*/) {
    return std::nullopt;
}

#endif

}
