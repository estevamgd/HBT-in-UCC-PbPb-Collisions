#pragma once

#include <array>

// HFsumET in GeV, with lower-inclusive / upper-exclusive intervals.
// Shared by raw multiplicities, correction weights, and signal/mixing.
inline constexpr std::array<double, 10> kAnalysisHFEdges = {
    3200., 3250., 3300., 3350., 3400., 3450., 3500., 3550., 3600., 3800.
};
