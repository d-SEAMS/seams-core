// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <vector>

namespace clump {

// Full symmetric CSR, one row per mask entry, in cloud indices. The
// largest masked component comes back in increasing cloud order.
std::vector<int> largestComponent(const std::vector<int> &offsets,
                                  const std::vector<int> &cols,
                                  const std::vector<char> &mask);

} // namespace clump
