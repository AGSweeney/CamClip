// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Access to the stored data of RigidTransform3 and Frame3 inside the library (no checks: the
// callers form valid data).
#pragma once

#include "camclip/geometry3.h"

namespace camclip {

struct RigidTransform3Access {
    static RigidTransform3 make(const double r[9], Vector3 t)
    {
        RigidTransform3 x;
        for (int i = 0; i < 9; ++i)
            x.m_r[i] = r[i];
        x.m_t = t;
        return x;
    }
    static const double* r(const RigidTransform3& x) { return x.m_r; }
};

struct Frame3Access {
    static Frame3 make(Point3 o, Vector3 x, Vector3 y, Vector3 z)
    {
        Frame3 f;
        f.m_o = o;
        f.m_x = x;
        f.m_y = y;
        f.m_z = z;
        return f;
    }
};

} // namespace camclip
