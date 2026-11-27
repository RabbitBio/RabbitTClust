#include "block_graph_sketch.h"
#include "BinDash.h"
#include "Sketch.h"
#include <stdexcept>

namespace rabbitgraph::detail {
struct CandidateSketcher::State {
    std::string backend;
    uint32_t k, bins;
    std::shared_ptr<const Sketch::kssd_parameter_t> kssd;
    explicit State(const Options &o) : backend(o.sketch), k(o.sketch_k), bins(o.sketch_bins) {
        if (backend != "none" && backend != "bindash" && backend != "kssd")
            throw std::invalid_argument("unknown candidate sketch backend");
        if (backend == "none") return;
        if (k < 7 || k > 32)
            throw std::invalid_argument("--sketch-k must be in 7..32");
        if (backend == "bindash") {
            if (!bins || bins % 64 || bins > 4096)
                throw std::invalid_argument("--sketch-bins must be a multiple of 64 in 64..4096");
        } else {
            // Limit the table universe to 2^24 rather than allowing accidental
            // multi-GiB initialization; matches RabbitTClust's usual maximum.
            if ((k & 1) || o.kssd_subk < 3 || o.kssd_subk > 6 ||
                o.kssd_drlevel > 3 || o.kssd_subk < o.kssd_drlevel + 3 ||
                k / 2 < o.kssd_subk)
                throw std::invalid_argument("KSSD needs even sketch-k, 3<=subk<=6, "
                                            "0<=drlevel<=3 and drlevel+3<=subk<=k/2");
            kssd = std::make_shared<const Sketch::kssd_parameter_t>(k / 2, o.kssd_subk,
                                                                  o.kssd_drlevel);
        }
    }
};
CandidateSketcher::CandidateSketcher(const Options &o) : state(std::make_shared<State>(o)) {}
std::vector<uint64_t> CandidateSketcher::features(const std::string &sequence) const {
    if (state->backend == "none" || sequence.size() < state->k) return {};
    if (state->backend == "bindash") {
        Sketch::BinDash sketch(state->bins / 64, state->k, 16, 42);
        sketch.update(sequence.data(), sequence.size());
        // Never index the sentinel signature of an empty sketch.
        if (!sketch.getRawNonempty()) return {};
        sketch.finalize();
        std::vector<uint64_t> result;
        result.reserve(state->bins);
        for (uint32_t bin = 0; bin < state->bins; ++bin)
            result.push_back((uint64_t(bin) << 16) | sketch.getBinValue(bin));
        return result;
    }
    Sketch::Kssd sketch(state->kssd, 42);
    sketch.update(sequence.c_str());
    sketch.finalize();
    if (state->kssd->half_k - state->kssd->drlevel > 8)
        return sketch.getHashes64();
    const auto &hashes = sketch.getHashes();
    return {hashes.begin(), hashes.end()};
}
uint64_t CandidateSketcher::shuffleFingerprint() const {
    return state->kssd ? state->kssd->shuffle_fingerprint : 0;
}
}
