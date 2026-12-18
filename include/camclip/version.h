// CamClip 1.1. SPDX-License-Identifier: MIT
#pragma once
namespace camclip {
// The version of the library, 1.1.0: the frozen planar API of version 1 and the opt-in 3D
// geometry (camclip/camclip3d.h). versionString() gives the same as text.
constexpr int versionMajor = 1;
constexpr int versionMinor = 1;
constexpr int versionPatch = 0;
constexpr const char* versionPreRelease = "";      // empty in a release
const char* versionString() noexcept;              // "1.1.0"
} // namespace camclip
