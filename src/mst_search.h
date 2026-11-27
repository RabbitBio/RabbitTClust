#ifndef RABBIT_MST_SEARCH_H
#define RABBIT_MST_SEARCH_H

#include <cmath>
#include <algorithm>
#include <iostream>
#include <limits>
#include <stdexcept>

// One policy shared by every sketch backend. Existing MST files carry no
// cutoff metadata, so callers that save/reuse a full tree must not truncate it.
inline double selectMstCutoff(double threshold, bool require_full) {
    if (!std::isfinite(threshold) || threshold < 0.0 || threshold > 1.0)
        throw std::invalid_argument("MST threshold must be finite and in [0,1]");
    const double cutoff = require_full ? 1.0 : threshold;
    std::cerr << "-----MST search mode=" << (require_full ? "unrestricted" : "threshold-forest")
              << " cutoff=" << cutoff << "\n";
    return cutoff;
}

inline void validateMstCutoff(double cutoff) {
    if (!std::isfinite(cutoff) || cutoff < 0.0 || cutoff > 1.0)
        throw std::invalid_argument("MST cutoff must be finite and in [0,1]");
}

// A deliberately loose integer bound; candidates near the boundary still use
// the original distance expression and inclusive comparison. One count of
// slack plus an FP guard avoids ceil()/inverse-transform boundary changes.
struct MstCountBound {
    bool enabled, containment;
    double factor;
    MstCountBound(double cutoff, int k, bool is_containment)
        : enabled(cutoff < 1.0), containment(is_containment),
          factor(std::exp(-cutoff * k) * (is_containment ? 1.0 : 0.5)) {}
    bool mayPass(int common, int a, int b) const {
        if (!enabled) return true;
        const double span = containment ? double(std::min(a, b)) : double(a) + double(b);
        const double bound = factor * span;
        const double guard = 16.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, span);
        return double(common) >= std::floor(std::max(0.0, bound - guard));
    }
};

#endif
