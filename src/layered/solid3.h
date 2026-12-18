// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Access to the stored slabs of a LayeredSolid inside the library, and the fault hook of the
// tests (V19).
#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "camclip/layered_solid.h"

namespace camclip {

struct LayeredSolidAccess {
    // A solid of slabs that already hold the invariants of layered_solid.h (no checks).
    static LayeredSolid make(const Frame3& frame, std::vector<Slab3>&& slabs)
    {
        LayeredSolid s(frame);
        s.m_slabs = std::move(slabs);
        return s;
    }
    static std::vector<Slab3>& slabs(LayeredSolid& s) noexcept { return s.m_slabs; }
};

namespace detail3 {

// For the tests only (per thread): while slab >= 0, every Boolean of solids treats the planar
// work of interval slab of its refinement as if the planar operation had reported status (an
// interval that needs no planar call gets a report of its own with that status), or throws
// std::bad_alloc there when badAlloc is set. Intervals covered by neither operand are not
// visited and never fault. materialAbove and airAbove treat their planar call number slab
// (counted from 0 in the order of the calls) the same way; a query with fewer calls never
// faults.
struct LayeredFaultForTest {
    std::int64_t slab = -1;
    Status       status = Status::Ok;
    bool         badAlloc = false;
};
void setLayeredFaultForTest(const LayeredFaultForTest& fault);
LayeredFaultForTest layeredFaultForTest();   // the calling thread's

} // namespace detail3
} // namespace camclip
