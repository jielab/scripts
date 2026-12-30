#pragma once
#include <cmath>
#include <stdexcept>
#include <limits>
#include <string>

namespace allele_frequency {
// gnomAD counts are integers. Invalid or uncalled values must never rank as zero.
inline double count_af(double ac, double an) {
    if (!(std::isfinite(ac) && std::isfinite(an) && an > 0 && ac >= 0 &&
          ac <= an && ac == std::floor(ac) && an == std::floor(an)))
        return std::numeric_limits<double>::quiet_NaN();
    return ac/an;
}
inline bool valid(double af) { return af >= 0 && af <= 1; }
inline long integer_count(const std::string &s) {
    std::size_t end = 0;
    long n = std::stol(s, &end);
    if (end != s.size()) throw std::invalid_argument("Noninteger allele count");
    return n;
}
}
