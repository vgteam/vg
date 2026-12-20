#include "plegma_consensus.hpp"

#ifdef VG_PLEGMA
#include "plegma.h"
#endif

namespace vg {

using namespace std;

#ifdef VG_PLEGMA

struct PlegmaModel {
    plegma_model* handle = nullptr;

    explicit PlegmaModel(plegma_model* model) : handle(model) {}
    ~PlegmaModel() {
        if (handle != nullptr) {
            plegma_model_free(handle);
        }
    }
    PlegmaModel(const PlegmaModel&) = delete;
    PlegmaModel& operator=(const PlegmaModel&) = delete;
};

bool have_plegma() {
    return true;
}

shared_ptr<const PlegmaModel> load_plegma_model(const string& path, string& error_out) {
    char error_buf[512] = {};
    plegma_model* loaded = plegma_model_load(path.c_str(), error_buf, sizeof(error_buf));
    if (loaded == nullptr) {
        error_out = error_buf[0] != '\0' ? string(error_buf)
                                             : "failed to load plegma homopolymer model: " + path;
        return nullptr;
    }
    error_out.clear();
    return make_shared<const PlegmaModel>(loaded);
}

optional<string> plegma_consensus(const vector<const string*>& reads,
                                  const vector<int32_t>* strands,
                                  const PlegmaModel* model) {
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
    const int32_t* strand_data = (model != nullptr && strands != nullptr
                                  && strands->size() == reads.size())
                                     ? strands->data()
                                     : nullptr;
    const plegma_model* model_handle = model != nullptr ? model->handle : nullptr;
    plegma_result* result = plegma_consensus_with_scratch(
        scratch.get(), reads.size(), sequences.data(), lengths.data(), nullptr, strand_data,
        model_handle, &options);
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

struct PlegmaModel {};

bool have_plegma() {
    return false;
}

shared_ptr<const PlegmaModel> load_plegma_model(const string& /*path*/, string& error_out) {
    error_out = "vg was built without plegma (make plegma=on PLEGMA_DIR=...)";
    return nullptr;
}

optional<string> plegma_consensus(const vector<const string*>& /*reads*/,
                                  const vector<int32_t>* /*strands*/,
                                  const PlegmaModel* /*model*/) {
    return std::nullopt;
}

#endif

}
