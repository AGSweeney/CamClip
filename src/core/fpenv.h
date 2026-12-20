// CamClip v1. SPDX-License-Identifier: MIT
//
// The floating-point environment of the library's computations.
//
// Every error bound of the library assumes IEEE arithmetic as the standard defines it: rounding
// to nearest, gradual underflow (a subnormal result is kept, not flushed to zero, and a
// subnormal operand is used as it is), and, on x87, the 64-bit precision of its long double
// stages (stage 1 of the exact kernel, its intervals and wide approximations, the filters of the
// cells, the pieces and the weld; all in src/arr). A caller's thread can hold another
// environment: a Windows thread made by CreateThread, _beginthreadex or the thread pool runs the
// x87 unit at 53 bits; a program built with -ffast-math (or linked with crtfastmath) sets
// flush-to-zero and denormals-are-zero; any caller can set another rounding mode with fesetround.
// Under any of them the bounds are false: decisions can be wrong, results can differ from the
// main thread's (G14) and the internal checks can return Fallback or Repaired.
//
// ExtendedPrecision is put first in every public function that can reach the computations: it
// reads the control registers and, only where they differ from the environment above, sets them
// for the call and restores the caller's when the call returns or throws. With the environment
// already right (the usual case) it costs a read and a compare per register per call. Nested
// guards (a public function called by another) find it right and do nothing.
//
//   x86 and x86-64 (GCC, Clang): the x87 control word, precision 64 bits (bits 8, 9) and rounding
//     to nearest (bits 10, 11); on x86-64 (and x86 with SSE) also MXCSR, rounding to nearest
//     (bits 13, 14), flush-to-zero (bit 15) and denormals-are-zero (bit 6) off. MXCSR's exception
//     flags (bits 0 to 5) are kept as the call left them.
//   AArch64 (GCC, Clang): FPCR, rounding to nearest (RMode, bits 22, 23), flush-to-zero (FZ,
//     bit 24; FZ16, bit 19) off, and the alternate handling of FEAT_AFP (FIZ, bit 0; AH, bit 1)
//     off.
//   Other targets and compilers: the rounding mode through <cfenv> (fegetround, fesetround); a
//     flush-to-zero mode there is not detected.
#pragma once

#if !(defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__) || defined(__aarch64__)))
#include <cfenv>
#endif

namespace camclip {
namespace detail {

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))

#if defined(__x86_64__) || defined(__SSE__)
#define CAMCLIP_FPENV_MXCSR 1
#endif

class ExtendedPrecision {
public:
    ExtendedPrecision() noexcept
    {
        unsigned short cw = 0;
        __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
        m_savedCw = cw;
        const unsigned short want = static_cast<unsigned short>((cw | kPrecisionControl) & ~kRoundingControl);
        m_changedCw = want != cw;
        if (m_changedCw)
            __asm__ __volatile__("fldcw %0" : : "m"(want) : "memory");
#if defined(CAMCLIP_FPENV_MXCSR)
        unsigned int csr = 0;
        __asm__ __volatile__("stmxcsr %0" : "=m"(csr) : : "memory");
        m_savedCsr = csr;
        const unsigned int wantCsr = csr & ~kMxcsrClear;
        m_changedCsr = wantCsr != csr;
        if (m_changedCsr)
            __asm__ __volatile__("ldmxcsr %0" : : "m"(wantCsr) : "memory");
#endif
    }
    ~ExtendedPrecision()
    {
        if (m_changedCw)
            __asm__ __volatile__("fldcw %0" : : "m"(m_savedCw) : "memory");
#if defined(CAMCLIP_FPENV_MXCSR)
        if (m_changedCsr) {
            unsigned int csr = 0;
            __asm__ __volatile__("stmxcsr %0" : "=m"(csr) : : "memory");
            const unsigned int back = (m_savedCsr & ~kMxcsrFlags) | (csr & kMxcsrFlags);
            __asm__ __volatile__("ldmxcsr %0" : : "m"(back) : "memory");
        }
#endif
    }
    ExtendedPrecision(const ExtendedPrecision&) = delete;
    ExtendedPrecision& operator=(const ExtendedPrecision&) = delete;

    // The precision control bits (8 and 9) of the x87 control word: 11 is 64 bits.
    static constexpr unsigned short kPrecisionControl = 0x0300;
    // The rounding control bits (10 and 11): 00 is to nearest.
    static constexpr unsigned short kRoundingControl = 0x0C00;
    // MXCSR: rounding control (bits 13, 14), flush-to-zero (15), denormals-are-zero (6).
    static constexpr unsigned int kMxcsrClear = 0x6000u | 0x8000u | 0x0040u;
    // MXCSR: the exception flags (bits 0 to 5).
    static constexpr unsigned int kMxcsrFlags = 0x003Fu;

private:
    unsigned short m_savedCw = 0;
    bool m_changedCw = false;
#if defined(CAMCLIP_FPENV_MXCSR)
    unsigned int m_savedCsr = 0;
    bool m_changedCsr = false;
#endif
};

// Whether the calling thread's x87 precision control is 64 bits (the kernel counts the
// decisions it comes to without it: xKernelLowPrecision; one read of the control word).
inline bool extendedPrecisionOn() noexcept
{
    unsigned short cw = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    return (cw & ExtendedPrecision::kPrecisionControl) == ExtendedPrecision::kPrecisionControl;
}

// Whether the calling thread's environment is the whole one above (for the tests).
inline bool fpEnvironmentOn() noexcept
{
    unsigned short cw = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    bool ok = (cw & ExtendedPrecision::kPrecisionControl) == ExtendedPrecision::kPrecisionControl &&
              (cw & ExtendedPrecision::kRoundingControl) == 0;
#if defined(CAMCLIP_FPENV_MXCSR)
    unsigned int csr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(csr) : : "memory");
    ok = ok && (csr & ExtendedPrecision::kMxcsrClear) == 0;
#endif
    return ok;
}

#elif defined(__GNUC__) && defined(__aarch64__)

class ExtendedPrecision {
public:
    ExtendedPrecision() noexcept
    {
        unsigned long long f = 0;
        __asm__ __volatile__("mrs %0, fpcr" : "=r"(f) : : "memory");
        m_saved = f;
        const unsigned long long want = f & ~kFpcrClear;
        m_changed = want != f;
        if (m_changed)
            __asm__ __volatile__("msr fpcr, %0" : : "r"(want) : "memory");
    }
    ~ExtendedPrecision()
    {
        if (m_changed)
            __asm__ __volatile__("msr fpcr, %0" : : "r"(m_saved) : "memory");
    }
    ExtendedPrecision(const ExtendedPrecision&) = delete;
    ExtendedPrecision& operator=(const ExtendedPrecision&) = delete;

    // FPCR: RMode (bits 22, 23), FZ (24), FZ16 (19), AH (1), FIZ (0).
    static constexpr unsigned long long kFpcrClear = 0xC00000ull | 0x1000000ull | 0x80000ull | 0x2ull | 0x1ull;

private:
    unsigned long long m_saved = 0;
    bool m_changed = false;
};

inline bool extendedPrecisionOn() noexcept { return true; }   // no x87 unit

inline bool fpEnvironmentOn() noexcept
{
    unsigned long long f = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(f) : : "memory");
    return (f & ExtendedPrecision::kFpcrClear) == 0;
}

#else

class ExtendedPrecision {
public:
    ExtendedPrecision() noexcept : m_saved(std::fegetround())
    {
        m_changed = m_saved != FE_TONEAREST;
        if (m_changed)
            std::fesetround(FE_TONEAREST);
    }
    ~ExtendedPrecision()
    {
        if (m_changed)
            std::fesetround(m_saved);
    }
    ExtendedPrecision(const ExtendedPrecision&) = delete;
    ExtendedPrecision& operator=(const ExtendedPrecision&) = delete;

private:
    int m_saved = FE_TONEAREST;
    bool m_changed = false;
};

inline bool extendedPrecisionOn() noexcept { return true; }   // no x87 unit known here

inline bool fpEnvironmentOn() noexcept { return std::fegetround() == FE_TONEAREST; }

#endif

} // namespace detail
} // namespace camclip
