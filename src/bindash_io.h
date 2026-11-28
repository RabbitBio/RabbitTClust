#ifndef RABBIT_BINDASH_IO_H
#define RABBIT_BINDASH_IO_H

#include "bindash_format.h"
#include "bindash_index.h"
#include <string>

namespace rabbit_bindash {
bool isSketchFolder(const std::string& folder);
format::Header sketchHeader(const std::string& folder);
void saveSketchFolder(const std::string& folder, const std::vector<SketchInfo>& sketches,
                      bool by_file, const Prepared* prepared, uint32_t bins, int k);
// Indexed loading uses the same Builder::finish/Prepared/NUMA path as FASTA
// construction. Direct/density modes retain native objects, just as FASTA does.
std::unique_ptr<Prepared> loadSketchFolder(const std::string& folder,
                      std::vector<SketchInfo>& sketches, bool& by_file,
                      int threads, bool prepare_index);
} // namespace rabbit_bindash
#endif
