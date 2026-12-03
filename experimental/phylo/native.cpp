// Experimental phylogeny adapter. Reuses the production construction-time
// BinDash index and exact threshold components. The unchanged MST grouping
// remains available for diagnostics; production clustering defaults are intact.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "bindash_index.h"
#include "bindash_mst.h"
#include "bindash_components.h"
#include "UnionFind.h"
#include "kseq.h"
#include <zlib.h>
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <climits>
#include <exception>
#include <fstream>
#include <iomanip>
#include <memory>
#include <numeric>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

KSEQ_INIT(gzFile, gzread)
namespace py = pybind11;

class Store {
    uint32_t bins_, groups_, words_;
    int k_;
    uint64_t seed_;
    std::vector<SketchInfo> metadata_;
    std::vector<uint64_t> packed_;
    std::vector<double> distances_;
    std::unique_ptr<rabbit_bindash::Prepared> prepared_;
    uint64_t pair_evaluations_ = 0;
    bool ready_ = false;
    void check(const std::vector<uint32_t>& ids) const {
        if (!ready_) throw std::runtime_error("Store has not completed building");
        for (auto id : ids) if (id >= names.size()) throw std::out_of_range("sample ID");
    }
    const uint64_t* row(uint32_t i) const {
        return prepared_ ? prepared_->data.signatures(i) : packed_.data() + size_t(i) * words_;
    }
    double distance(uint32_t i, uint32_t j) const {
        return distances_[Sketch::BinDash::countSameBits(row(i), row(j), groups_, 16)];
    }
public:
    std::vector<std::string> names;
    double sketch_seconds = 0, index_seconds = 0, grouping_seconds = 0;
    std::string grouping_log;
    Store(uint32_t bins, int k, uint64_t seed)
        : bins_(bins), groups_(bins / 64), words_(groups_ * 16), k_(k), seed_(seed), distances_(bins + 1) {
        if (!bins || bins % 64 || k <= 0 || k > 32) throw std::invalid_argument("invalid bins/k");
        const double p = std::ldexp(1.0, -16);
        for (uint32_t m = 0; m <= bins; ++m) {
            const double j = std::clamp((double(m) / bins - p) / (1.0 - p), 0.0, 1.0);
            distances_[m] = j >= 1 ? 0 : j <= 0 ? 1 : std::clamp(-std::log(2*j/(1+j)) / k, 0.0, 1.0);
        }
    }
    void build(const std::vector<std::string>& paths, const std::vector<std::string>& labels,
               int threads, bool indexed) {
        if (threads <= 0 || paths.empty() || paths.size() != labels.size() || paths.size() > INT_MAX)
            throw std::invalid_argument("invalid build input");
        if (!names.empty()) throw std::runtime_error("Store can only be built once");
        names = labels;
        metadata_.resize(paths.size());
        for (size_t i = 0; i < paths.size(); ++i) {
            metadata_[i].id = int(i); metadata_[i].kmerSize = k_;
            metadata_[i].sketchSize = bins_; metadata_[i].fileName = paths[i];
        }
        std::unique_ptr<rabbit_bindash::Builder> builder;
        if (indexed) builder.reset(new rabbit_bindash::Builder(bins_, threads));
        else packed_.resize(paths.size() * words_);
        std::vector<std::exception_ptr> errors(paths.size());
        py::gil_scoped_release release;
        const double started = omp_get_wtime();
        #pragma omp parallel num_threads(threads)
        {
            Sketch::BinDash scratch(groups_, k_, 16, seed_);
            std::vector<uint16_t> values(bins_);
            #pragma omp for schedule(dynamic)
            for (size_t i = 0; i < paths.size(); ++i) {
                gzFile file = nullptr;
                kseq_t* seq = nullptr;
                try {
                    auto& sketch = indexed ? builder->scratch(k_, seed_) : scratch;
                    if (!indexed) sketch.reset();
                    file = gzopen(paths[i].c_str(), "r");
                    if (!file) throw std::runtime_error("cannot open " + paths[i]);
                    seq = kseq_init(file);
                    int length;
                    uint64_t total = 0;
                    while ((length = kseq_read(seq)) >= 0) {
                        sketch.update(seq->seq.s, uint64_t(length)); total += length;
                    }
                    if (length < -1 || !total) throw std::runtime_error("invalid/empty FASTA " + paths[i]);
                    metadata_[i].totalSeqLength = total;
                    if (indexed) builder->finishSketch(sketch, uint32_t(i));
                    else sketch.finishInto(values.data(), packed_.data() + i * words_);
                } catch (...) { errors[i] = std::current_exception(); }
                if (seq) kseq_destroy(seq);
                if (file) gzclose(file);
            }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        sketch_seconds = omp_get_wtime() - started; // includes streaming posting emission
        if (indexed) {
            const double compact = omp_get_wtime();
            prepared_ = builder->finish(metadata_, threads);
            index_seconds = omp_get_wtime() - compact;
        }
        ready_ = true;
    }
    std::vector<uint32_t> components(double threshold, int threads, const std::string& method, bool profile) {
        if (threads <= 0 || !std::isfinite(threshold) || threshold < 0 || threshold > 1)
            throw std::invalid_argument("invalid threshold/thread count");
        if (!ready_) throw std::runtime_error("Store has not completed building");
        if (!prepared_) throw std::runtime_error("index required for components");
        py::gil_scoped_release release;
        const double started = omp_get_wtime();
        if (method == "components" || method == "components-basic") {
            rabbit_bindash::ComponentStats stats;
            auto labels = rabbit_bindash::connectedComponents(*prepared_, threads, threshold, &stats, profile, method != "components-basic");
            grouping_seconds = omp_get_wtime() - started;
            std::ostringstream log;
            log << "-----BinDash direct threshold components: vertices=" << names.size()
                << " unique=" << stats.unique << " cutoff=" << threshold
                << " posting_visits=" << stats.posting_visits << " candidates=" << stats.candidates
                << " native_comparisons=" << stats.comparisons << " connected_skips=" << stats.connected_skips
                << " verified_edges=" << stats.verified_edges << " unions=" << stats.unions
                << " counted_queries=" << stats.counted_queries << " packed_groups=" << stats.packed_groups
                << " coarse_bits=" << stats.coarse_bits << " coarse_rejections=" << stats.coarse_rejections
                << " accelerator_bytes=" << stats.accelerator_bytes << " accelerator_seconds=" << stats.accelerator_seconds
                << " duplicate_seconds=" << stats.duplicate_seconds << " search_seconds=" << stats.search_seconds
                << " canonicalize_seconds=" << stats.canonicalize_seconds
                << " lookup_worker_seconds=" << stats.lookup_worker_seconds
                << " order_worker_seconds=" << stats.order_worker_seconds
                << " scan_worker_seconds=" << stats.scan_worker_seconds
                << " verification_worker_seconds=" << stats.verification_worker_seconds
                << " seconds=" << grouping_seconds << '\n';
            grouping_log = log.str(); std::cerr << grouping_log;
            return labels;
        }
        if (method != "mst") throw std::invalid_argument("unknown grouping method");
        std::ostringstream log;
        auto* old = std::cerr.rdbuf(log.rdbuf());
        std::vector<EdgeInfo> edges;
        try { edges = compute_bindash_mst(metadata_, threads, prepared_.get(), threshold); }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        grouping_log = log.str(); std::cerr << grouping_log;
        UnionFind uf(int(names.size()));
        for (const auto& e : edges) uf.merge(e.preNode, e.sufNode);
        std::vector<uint32_t> roots(names.size(), UINT32_MAX), labels(names.size());
        uint32_t count = 0;
        // Canonicalize component IDs by first input member, like scipy.csgraph.
        for (uint32_t i = 0; i < names.size(); ++i) {
            const auto root = uf.find(int(i));
            if (roots[root] == UINT32_MAX) roots[root] = count++;
            labels[i] = roots[root];
        }
        uf.clear(); grouping_seconds = omp_get_wtime() - started;
        return labels;
    }
    void release_index(int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        if (!prepared_) return;
        py::gil_scoped_release release;
        packed_.resize(names.size() * words_);
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t i = 0; i < names.size(); ++i)
            std::copy_n(prepared_->data.signatures(uint32_t(i)), words_, packed_.data() + i * words_);
        prepared_.reset(); // no index/NUMA copies carried into placement
    }
    std::vector<uint32_t> farthest_first(uint32_t budget, const std::vector<uint32_t>& priority,
                                         py::array_t<double, py::array::c_style> cache, int threads) {
        // cache[selection_step, original_sample] retains every selected-to-all
        // distance. Previous selected pairs are copied symmetrically, never
        // recomputed. The caller may supply a writable, file-backed memmap.
        check(priority);
        const size_t n = names.size();
        if (threads <= 0 || budget < 4 || budget > n || priority.size() != n ||
            !cache.writeable() || cache.ndim() != 2 || cache.shape(0) != budget ||
            cache.shape(1) != py::ssize_t(n)) throw std::invalid_argument("invalid farthest-first input");
        std::vector<uint32_t> rank(n, UINT32_MAX), selected_rank(n, UINT32_MAX), order(budget);
        for (uint32_t i = 0; i < priority.size(); ++i) {
            if (rank[priority[i]] != UINT32_MAX) throw std::invalid_argument("priority must be a permutation");
            rank[priority[i]] = i;
        }
        std::vector<double> nearest(n, std::numeric_limits<double>::infinity()), best_value(threads);
        std::vector<uint32_t> best_id(threads, UINT32_MAX);
        double* values = cache.mutable_data();
        uint32_t chosen = priority.front(), center = chosen;
        py::gil_scoped_release release;
        // One persistent team avoids creating a parallel region at each of B steps.
        #pragma omp parallel num_threads(threads)
        {
            const int tid = omp_get_thread_num();
            for (uint32_t step = 0; step < budget; ++step) {
                #pragma omp single
                { center = chosen; order[step] = center; selected_rank[center] = step; }
                double local_best = -1;
                uint32_t local_id = UINT32_MAX;
                #pragma omp for schedule(static) nowait
                for (size_t i = 0; i < n; ++i) {
                    double d;
                    if (selected_rank[i] < step) d = values[size_t(selected_rank[i]) * n + center];
                    else if (i == center) d = 0;
                    else {
                        d = distance(center, uint32_t(i));
                        nearest[i] = std::min(nearest[i], d);
                        if (nearest[i] > local_best || (nearest[i] == local_best &&
                            (local_id == UINT32_MAX || rank[i] < rank[local_id]))) {
                            local_best = nearest[i]; local_id = uint32_t(i);
                        }
                    }
                    values[size_t(step) * n + i] = d;
                }
                best_value[tid] = local_best; best_id[tid] = local_id;
                #pragma omp barrier
                #pragma omp single
                {
                    double best = -1; chosen = UINT32_MAX;
                    for (int t = 0; t < omp_get_num_threads(); ++t) {
                        const auto id = best_id[t];
                        if (id != UINT32_MAX && (best_value[t] > best || (best_value[t] == best &&
                            (chosen == UINT32_MAX || rank[id] < rank[chosen])))) {
                            best = best_value[t]; chosen = id;
                        }
                    }
                }
            }
        }
        pair_evaluations_ += uint64_t(budget) * n - uint64_t(budget) * (budget + 1) / 2;
        return order;
    }
    void cached_matrix(const std::string& path, const std::vector<uint32_t>& ids,
                       const std::vector<uint32_t>& order,
                       py::array_t<double, py::array::c_style> cache) const {
        check(ids); check(order);
        const size_t n = names.size();
        if (cache.ndim() != 2 || cache.shape(0) != py::ssize_t(order.size()) ||
            cache.shape(1) != py::ssize_t(n)) throw std::invalid_argument("invalid cached distance shape");
        std::vector<uint32_t> rank(n, UINT32_MAX);
        for (uint32_t i = 0; i < order.size(); ++i) {
            if (rank[order[i]] != UINT32_MAX) throw std::invalid_argument("duplicate cached center");
            rank[order[i]] = i;
        }
        for (auto id : ids) if (rank[id] == UINT32_MAX) throw std::invalid_argument("missing cached center");
        const double* values = cache.data();
        py::gil_scoped_release release;
        std::ofstream output(path);
        if (!output) throw std::runtime_error("cannot create cached PHYLIP matrix");
        output << ids.size() << '\n' << std::setprecision(17);
        for (size_t i = 0; i < ids.size(); ++i) {
            output << names[ids[i]];
            for (size_t j = 0; j < i; ++j) output << '\t' << values[size_t(rank[ids[i]]) * n + ids[j]];
            output << '\n';
        }
        if (!output) throw std::runtime_error("cached PHYLIP matrix write failed");
    }
    py::array_t<double> rectangle(const std::vector<uint32_t>& queries,
                                   const std::vector<uint32_t>& targets, int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        check(queries); check(targets);
        py::array_t<double> out({py::ssize_t(queries.size()), py::ssize_t(targets.size())});
        auto* data = out.mutable_data();
        {
            py::gil_scoped_release release;
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i = 0; i < queries.size(); ++i)
                for (size_t j = 0; j < targets.size(); ++j)
                    data[i * targets.size() + j] = distance(queries[i], targets[j]);
        }
        pair_evaluations_ += uint64_t(queries.size()) * targets.size();
        return out;
    }
    void matrix(const std::string& path, const std::vector<uint32_t>& ids, int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        check(ids);
        py::gil_scoped_release release;
        std::ofstream output(path);
        if (!output) throw std::runtime_error("cannot create PHYLIP matrix");
        output << ids.size() << '\n' << std::setprecision(17);
        const size_t batch = 128, n = ids.size();
        std::vector<double> buffer(batch * n);
        for (size_t begin = 0; begin < n; begin += batch) {
            const size_t end = std::min(n, begin + batch);
            #pragma omp parallel for num_threads(threads) schedule(dynamic)
            for (size_t i = begin; i < end; ++i)
                for (size_t j = 0; j < i; ++j) buffer[(i-begin)*n+j] = distance(ids[i], ids[j]);
            for (size_t i = begin; i < end; ++i) {
                output << names[ids[i]];
                for (size_t j = 0; j < i; ++j) output << '\t' << buffer[(i-begin)*n+j];
                output << '\n';
            }
        }
        if (!output) throw std::runtime_error("PHYLIP matrix write failed");
        pair_evaluations_ += n * (n-1) / 2;
    }
    void save_packed(const std::string& path) const {
        if (!ready_) throw std::runtime_error("Store has not completed building");
        std::ofstream output(path, std::ios::binary);
        const uint64_t n = names.size();
        output.write(reinterpret_cast<const char*>(&n), sizeof(n));
        for (uint32_t i = 0; i < n; ++i)
            output.write(reinterpret_cast<const char*>(row(i)), words_ * sizeof(uint64_t));
        if (!output) throw std::runtime_error("packed write failed");
    }
    uint64_t pair_evaluations() const { return pair_evaluations_; }
};

PYBIND11_MODULE(_native, module) {
    py::class_<Store>(module, "Store")
        .def(py::init<uint32_t, int, uint64_t>())
        .def("build", &Store::build)
        .def("components", &Store::components, py::arg("threshold"), py::arg("threads"),
             py::arg("method") = "components", py::arg("profile") = false)
        .def("release_index", &Store::release_index).def("rectangle", &Store::rectangle)
        .def("farthest_first", &Store::farthest_first, py::arg("budget"), py::arg("priority"),
             py::arg("cache").noconvert(), py::arg("threads"))
        .def("cached_matrix", &Store::cached_matrix, py::arg("path"), py::arg("ids"),
             py::arg("order"), py::arg("cache").noconvert())
        .def("matrix", &Store::matrix).def("save_packed", &Store::save_packed)
        .def_readonly("names", &Store::names).def_readonly("sketch_seconds", &Store::sketch_seconds)
        .def_readonly("index_seconds", &Store::index_seconds).def_readonly("grouping_seconds", &Store::grouping_seconds)
        .def_readonly("grouping_log", &Store::grouping_log).def_property_readonly("pair_evaluations", &Store::pair_evaluations);
}
