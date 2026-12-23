// CamClip 1.1. SPDX-License-Identifier: MIT
#pragma once
namespace camclip {
// The version of the library, 1.4.1: the frozen planar API of version 1 and the opt-in 3D
// geometry (camclip/camclip3d.h). versionString() gives the same as text.
constexpr int versionMajor = 1;
constexpr int versionMinor = 4;
constexpr int versionPatch = 1;
constexpr const char* versionPreRelease = "";      // empty in a release
const char* versionString() noexcept;              // "1.4.1"
} // namespace camclip
