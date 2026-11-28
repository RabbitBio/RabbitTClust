#include "bindash_io.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sys/stat.h>
#include <omp.h>

namespace rabbit_bindash {
namespace {
using namespace format;
std::ifstream input(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open " + path);
    return in;
}
std::string readString(std::istream& in, uint32_t length) {
    if (length > (1U << 24)) throw std::invalid_argument("Invalid sketch metadata string length");
    std::string value(length, '\0');
    readExact(in, value.data(), length); return value;
}
uint32_t stringSize(const std::string& value) {
    if (value.size() > (1U << 24)) throw std::invalid_argument("Sketch metadata string too long");
    return uint32_t(value.size());
}
void readMetadata(const std::string& folder, uint64_t count,
                  std::vector<SketchInfo>& sketches, bool& by_file) {
    auto in = input(folder + "/info.sketch");
    const uint8_t mode = read<uint8_t>(in);
    if (mode > 1 || read<uint64_t>(in) != count || fileSize(in) < 9 + count * (mode ? 24 : 16))
        throw std::invalid_argument("BinDash metadata mode/count/size mismatch");
    by_file = mode != 0;
    sketches.resize(count);
    for (auto& sketch : sketches) {
        const uint32_t a = read<uint32_t>(in), b = read<uint32_t>(in);
        if (by_file) {
            const uint32_t c = read<uint32_t>(in);
            const int32_t strand = int32_t(read<uint32_t>(in));
            sketch.totalSeqLength = read<uint64_t>(in);
            sketch.fileName = readString(in, a);
            SequenceInfo seq;
            seq.name = readString(in, b); seq.comment = readString(in, c); seq.strand = strand;
            sketch.fileSeqs.push_back(std::move(seq));
        } else {
            sketch.seqInfo.strand = int32_t(read<uint32_t>(in));
            const uint32_t length = read<uint32_t>(in);
            if (length > uint32_t(INT32_MAX)) throw std::invalid_argument("Invalid sketch sequence length");
            sketch.seqInfo.length = int(length);
            sketch.seqInfo.name = readString(in, a); sketch.seqInfo.comment = readString(in, b);
        }
    }
    if (in.peek() != std::char_traits<char>::eof())
        throw std::invalid_argument("Unexpected trailing sketch metadata");
}
void writeMetadata(std::ostream& out, const std::vector<SketchInfo>& sketches, bool by_file) {
    write<uint8_t>(out, by_file); write<uint64_t>(out, sketches.size());
    for (const auto& sketch : sketches) {
        if (by_file) {
            if (sketch.fileSeqs.empty()) throw std::invalid_argument("Missing sketch sequence metadata");
            const auto& seq = sketch.fileSeqs.front();
            write<uint32_t>(out, stringSize(sketch.fileName));
            write<uint32_t>(out, stringSize(seq.name)); write<uint32_t>(out, stringSize(seq.comment));
            write<uint32_t>(out, uint32_t(seq.strand)); write<uint64_t>(out, sketch.totalSeqLength);
            writeExact(out, sketch.fileName.data(), sketch.fileName.size());
            writeExact(out, seq.name.data(), seq.name.size()); writeExact(out, seq.comment.data(), seq.comment.size());
        } else {
            const auto& seq = sketch.seqInfo;
            write<uint32_t>(out, stringSize(seq.name)); write<uint32_t>(out, stringSize(seq.comment));
            write<uint32_t>(out, uint32_t(seq.strand)); write<uint32_t>(out, uint32_t(seq.length));
            writeExact(out, seq.name.data(), seq.name.size()); writeExact(out, seq.comment.data(), seq.comment.size());
        }
    }
}
} // namespace

bool isSketchFolder(const std::string& folder) {
    std::ifstream in(folder + "/hash.sketch", std::ios::binary);
    unsigned char bytes[4];
    return bool(in.read(reinterpret_cast<char*>(bytes), 4)) && format::decode<uint32_t>(bytes) == format::algorithm;
}
format::Header sketchHeader(const std::string& folder) {
    auto in = input(folder + "/hash.sketch");
    const auto header = format::readHeader(in);
    format::checkPayloadSize(in, header); return header;
}

void saveSketchFolder(const std::string& folder, const std::vector<SketchInfo>& sketches,
                      bool by_file, const Prepared* prepared, uint32_t bins, int k) {
    using namespace format;
    Header h; h.bins = bins; h.k = k; h.count = sketches.size();
    if (prepared) {
        prepared->data.validateInput(sketches);
        h.bins = prepared->data.bins; h.k = prepared->data.k; h.seed = prepared->data.seed;
    } else if (!sketches.empty()) {
        if (!sketches.front().binDash) throw std::invalid_argument("Missing BinDash sketch to save");
        const auto& value = *sketches.front().binDash;
        h.bins = value.getNumBins(); h.bits = value.getBbits(); h.k = value.getKmerSize(); h.seed = value.getSeed();
    }
    validate(h);
    if (mkdir(folder.c_str(), 0775) != 0 && errno != EEXIST)
        throw std::runtime_error("Cannot create sketch folder " + folder);
    if (std::ifstream(folder + "/hash.sketch") || std::ifstream(folder + "/info.sketch"))
        throw std::runtime_error("Sketch folder already contains sketch files: " + folder);
    const auto hash_temp = folder + "/hash.sketch.partial", info_temp = folder + "/info.sketch.partial";
    try {
        std::ofstream meta(info_temp, std::ios::binary), out(hash_temp, std::ios::binary);
        if (!meta || !out) throw std::runtime_error("Cannot create BinDash sketch files");
        writeMetadata(meta, sketches, by_file); meta.close();
        if (!meta) throw std::runtime_error("Cannot finish BinDash metadata file");
        writeHeader(out, h);
        std::vector<unsigned char> record(h.recordBytes());
        for (size_t i = 0; i < sketches.size(); ++i) {
            if (sketches[i].id < 0) throw std::invalid_argument("Invalid BinDash original ID");
            const uint64_t* packed;
            uint32_t occupied;
            if (prepared) {
                packed = prepared->data.signatures(i); occupied = prepared->data.rawNonempty(i);
            } else {
                if (!sketches[i].binDash) throw std::invalid_argument("Missing BinDash sketch to save");
                const auto& value = *sketches[i].binDash;
                if (value.getNumBins() != h.bins || value.getBbits() != h.bits ||
                    value.getKmerSize() != int(h.k) || value.getSeed() != h.seed)
                    throw std::invalid_argument("Incompatible BinDash sketch parameters");
                packed = value.packedSignatures().data(); occupied = value.getRawNonempty();
            }
            encode<uint32_t>(record.data(), uint32_t(sketches[i].id));
            encode<uint32_t>(record.data() + 4, occupied);
            for (size_t w = 0; w < h.words(); ++w) encode<uint64_t>(record.data() + 8 + w * 8, packed[w]);
            writeExact(out, record.data(), record.size());
        }
        out.close();
        if (!out) throw std::runtime_error("Cannot finish BinDash sketch file");
        if (std::rename(info_temp.c_str(), (folder + "/info.sketch").c_str()) ||
            std::rename(hash_temp.c_str(), (folder + "/hash.sketch").c_str()))
            throw std::runtime_error("Cannot publish BinDash sketch files");
    } catch (...) {
        std::remove(hash_temp.c_str()); std::remove(info_temp.c_str()); throw;
    }
    std::cerr << "-----saved native BinDash sketches into: " << folder << '\n';
}

std::unique_ptr<Prepared> loadSketchFolder(const std::string& folder,
                      std::vector<SketchInfo>& sketches, bool& by_file,
                      int threads, bool prepare_index) {
    using namespace format;
    if (threads < 1 || !sketches.empty()) throw std::invalid_argument("Invalid BinDash load request");
    const auto started = std::chrono::steady_clock::now();
    auto in = input(folder + "/hash.sketch");
    const Header h = readHeader(in); checkPayloadSize(in, h);
    if (h.origin == Synthetic)
        std::cerr << "-----SIMULATED BinDash input: synthetic signatures; runtime applies only to this simulated workload\n";
    readMetadata(folder, h.count, sketches, by_file);
    std::unique_ptr<Builder> builder;
    if (prepare_index) builder.reset(new Builder(h.bins, threads));
    const size_t batch = std::max<size_t>(1, std::min<size_t>(4096, (8U << 20) / h.recordBytes()));
    std::vector<unsigned char> buffer(batch * h.recordBytes());
    std::vector<std::vector<uint64_t>> packed(threads, std::vector<uint64_t>(h.words()));
    std::vector<std::exception_ptr> errors(threads);
    try {
        for (size_t begin = 0; begin < h.count; begin += batch) {
            const size_t count = std::min<size_t>(batch, h.count - begin);
            readExact(in, buffer.data(), count * h.recordBytes());
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t offset = 0; offset < count; ++offset) {
                const int tid = omp_get_thread_num();
                if (errors[tid]) continue;
                try {
                    const auto* record = buffer.data() + offset * h.recordBytes();
                    const uint32_t id = decode<uint32_t>(record), occupied = decode<uint32_t>(record + 4);
                    if (id > uint32_t(INT32_MAX) || occupied > h.bins)
                        throw std::invalid_argument("Invalid BinDash record ID/occupancy");
                    auto& words = packed[tid];
                    for (size_t w = 0; w < h.words(); ++w) words[w] = decode<uint64_t>(record + 8 + w * 8);
                    auto& info = sketches[begin + offset];
                    info.id = int(id); info.kmerSize = h.k; info.sketchSize = h.bins;
                    if (builder) builder->appendPacked(words.data(), words.size(), occupied, id, h.k, h.seed);
                    else info.binDash = new Sketch::BinDash(Sketch::BinDash::fromPacked(
                        h.bins / 64, h.k, h.bits, h.seed, occupied, words));
                } catch (...) { errors[tid] = std::current_exception(); }
            }
            for (const auto& error : errors) if (error) std::rethrow_exception(error);
        }
        // FASTA construction uses this same order for both Greedy and MST.
        // Preserve original IDs, including gaps after min-length filtering.
        std::vector<int> ids; ids.reserve(sketches.size());
        for (const auto& info : sketches) ids.push_back(info.id);
        std::sort(ids.begin(), ids.end());
        if (std::adjacent_find(ids.begin(), ids.end()) != ids.end())
            throw std::invalid_argument("Duplicate BinDash original IDs");
        std::sort(sketches.begin(), sketches.end(), by_file ? cmpGenomeSize : cmpSeqSize);
        std::unique_ptr<Prepared> prepared;
        if (builder) prepared = builder->finish(sketches, threads);
        std::cerr << "-----BinDash presketched prepared: genomes=" << sketches.size()
                  << " bins=" << h.bins << " bits=" << h.bits << " k=" << h.k
                  << " seed=" << h.seed << " storage=" << (prepared ? "flat-prepared" : "native-objects")
                  << " load_and_index_seconds=" << std::chrono::duration<double>(
                      std::chrono::steady_clock::now() - started).count() << '\n';
        return prepared;
    } catch (...) {
        for (auto& info : sketches) { delete info.binDash; info.binDash = nullptr; }
        throw;
    }
}
} // namespace rabbit_bindash
