// CamClip v1. SPDX-License-Identifier: MIT
//
// Reads a double from the whole of [first, last), as std::from_chars does in its general format:
// no leading space, no '+', no hexadecimal form, every character used. Where the standard library
// has no from_chars for floating point (libc++ before LLVM 20, the one of Apple's older Xcode),
// strtod reads it under the same rules.
#pragma once

#include <charconv>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <string>
#include <system_error>

namespace camclip {
namespace test {

inline bool parseDoubleField(const char* first, const char* last, double& out)
{
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
    const std::from_chars_result r = std::from_chars(first, last, out);
    return r.ec == std::errc() && r.ptr == last;
#else
    if (first == last)
        return false;
    const char* p = first;
    if (*p == '-')
        ++p;
    if (p == last)
        return false;
    // from_chars takes a digit, a '.', or the words inf and nan here; never a sign, a space or 0x.
    const char c = *p;
    const bool digitOrDot = (c >= '0' && c <= '9') || c == '.';
    const bool word = c == 'i' || c == 'I' || c == 'n' || c == 'N';
    if (!digitOrDot && !word)
        return false;
    if (c == '0' && p + 1 != last && (p[1] == 'x' || p[1] == 'X'))
        return false;
    const std::string text(first, last);
    char* end = nullptr;
    errno = 0;
    const double value = std::strtod(text.c_str(), &end);
    if (end != text.c_str() + text.size())
        return false;
    // from_chars reports out of range only where the value overflows or is lost to zero.
    if (errno == ERANGE && (std::isinf(value) || value == 0.0))
        return false;
    out = value;
    return true;
#endif
}

} // namespace test
} // namespace camclip
