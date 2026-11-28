#ifndef RABBIT_BINDASH_FORMAT_H
#define RABBIT_BINDASH_FORMAT_H

#include <cstdint>
#include <cstring>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

// Versioned little-endian format for finalized BinDash signatures.
namespace rabbit_bindash {
namespace format {
constexpr uint32_t algorithm = 7;
constexpr uint32_t version = 1;
constexpr uint64_t header_bytes = 48;
enum Origin : uint32_t { Native = 0, Synthetic = 1 };
struct Header {
    uint32_t bins = 1024, bits = 16, k = 21;
    uint64_t seed = 42, count = 0;
    uint32_t origin = Native;
    size_t words() const { return size_t(bins / 64) * bits; }
    uint64_t recordBytes() const { return 8 + uint64_t(words()) * 8; }
};

inline void readExact(std::istream& in, void* data, size_t size) {
    if (size && !in.read(static_cast<char*>(data), size))
        throw std::runtime_error("Truncated or unreadable sketch file");
}
inline void writeExact(std::ostream& out, const void* data, size_t size) {
    if (size && !out.write(static_cast<const char*>(data), size))
        throw std::runtime_error("Cannot write sketch file");
}
template<class T> inline T decode(const unsigned char* bytes) {
    static_assert(std::is_unsigned<T>::value, "unsigned disk fields only");
    T value = 0;
    for (size_t i = 0; i < sizeof(T); ++i) value |= T(bytes[i]) << (8 * i);
    return value;
}
template<class T> inline void encode(unsigned char* bytes, T value) {
    static_assert(std::is_unsigned<T>::value, "unsigned disk fields only");
    for (size_t i = 0; i < sizeof(T); ++i) bytes[i] = static_cast<unsigned char>(value >> (8 * i));
}
template<class T> inline T read(std::istream& in) {
    unsigned char bytes[sizeof(T)]; readExact(in, bytes, sizeof bytes);
    return decode<T>(bytes);
}
template<class T> inline void write(std::ostream& out, T value) {
    unsigned char bytes[sizeof(T)]; encode(bytes, value); writeExact(out, bytes, sizeof bytes);
}
inline void validate(const Header& h) {
    if (!h.bins || h.bins % 64 || h.bins > (1U << 20) || h.bits != 16 ||
        !h.k || h.k > 32 || h.count > uint64_t(std::numeric_limits<int>::max()) ||
        h.origin > Synthetic)
        throw std::invalid_argument("Invalid or unsupported BinDash sketch parameters");
}
inline Header readHeader(std::istream& in) {
    if (read<uint32_t>(in) != algorithm)
        throw std::invalid_argument("Expected a BinDash sketch file; MinHash hashes cannot be loaded as BinDash");
    char magic[8]; readExact(in, magic, sizeof magic);
    if (std::memcmp(magic, "RTBND001", 8) || read<uint32_t>(in) != version)
        throw std::invalid_argument("Unsupported BinDash sketch format/version");
    Header h;
    h.bins = read<uint32_t>(in); h.bits = read<uint32_t>(in); h.k = read<uint32_t>(in);
    h.seed = read<uint64_t>(in); h.count = read<uint64_t>(in); h.origin = read<uint32_t>(in);
    validate(h); return h;
}
inline void writeHeader(std::ostream& out, const Header& h) {
    validate(h);
    write<uint32_t>(out, algorithm); writeExact(out, "RTBND001", 8);
    write<uint32_t>(out, version); write<uint32_t>(out, h.bins);
    write<uint32_t>(out, h.bits); write<uint32_t>(out, h.k);
    write<uint64_t>(out, h.seed); write<uint64_t>(out, h.count); write<uint32_t>(out, h.origin);
}
inline uint64_t fileSize(std::istream& in) {
    const auto pos = in.tellg(); in.seekg(0, std::ios::end);
    const auto end = in.tellg();
    if (pos < 0 || end < 0) throw std::runtime_error("Cannot determine sketch file size");
    in.seekg(pos); return static_cast<uint64_t>(end);
}
inline void checkPayloadSize(std::istream& in, const Header& h) {
    if (fileSize(in) != header_bytes + h.count * h.recordBytes())
        throw std::invalid_argument("BinDash sketch payload size/count mismatch");
}
} // namespace format
} // namespace rabbit_bindash
#endif
