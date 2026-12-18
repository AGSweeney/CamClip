// CamClip v1. SPDX-License-Identifier: MIT
//
// sides, within, avoids, crosses and their Locator forms: which kinds of
// piece clipOpen returns for one path, from the same classification (clip/clipcore.h), so
// that the answers agree with the pieces by construction. Each stops as soon as its answer is
// known: sides() when all three kinds are found, within() at the first Outside stretch,
// avoids() at the first Inside one, crosses() when both are found.
//
// An empty path and a path of no length have no piece: sides() is all false, within() and
// avoids() are true, crosses() is false. Input outside the input domain (options.h,
// a path, a region or an Options eps, and a Locator made from a region
// or paths outside it) is refused: sides() is all false and within(), avoids() and crosses()
// are false, the safe answer. The Locator forms answer for a Locator made from a region; one
// made from paths has no region, and answers as for an empty set of pieces.

#include "clip/clipcore.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

const unsigned kAll = detail::kKindInside | detail::kKindOutside | detail::kKindBoundary;

PathSides sidesOn(const Region& region, const Path& path, const Options& opt, unsigned stopWhen)
{
    if (!inDomain(path) || !inDomain(region) || !inDomain(opt)) return PathSides();
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    return detail::sidesWithTable(table, region.empty(), region.bounds(), path, opt, stopWhen);
}

} // namespace

PathSides sides(const Path& path, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return sidesOn(region, path, opt, kAll);
}

bool within(const Path& path, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path) || !inDomain(region) || !inDomain(opt)) return false;   // refused
    return !sidesOn(region, path, opt, detail::kKindOutside).outside;
}

bool avoids(const Path& path, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path) || !inDomain(region) || !inDomain(opt)) return false;   // refused
    return !sidesOn(region, path, opt, detail::kKindInside).inside;
}

bool crosses(const Path& path, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    const PathSides s = sidesOn(region, path, opt, detail::kKindInside | detail::kKindOutside);
    return s.inside && s.outside;
}

PathSides Locator::sides(const Path& path) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (m_impl == nullptr || !m_impl->isRegion || m_impl->refused || !inDomain(path))
        return PathSides();
    return detail::sidesWithTable(m_impl->table, m_impl->region.empty(), m_impl->region.bounds(),
                                  path, Options(), kAll);
}

bool Locator::within(const Path& path) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path) || (m_impl != nullptr && m_impl->refused))
        return false;                            // refused
    if (m_impl == nullptr || !m_impl->isRegion)
        return true;
    return !detail::sidesWithTable(m_impl->table, m_impl->region.empty(), m_impl->region.bounds(),
                                   path, Options(), detail::kKindOutside).outside;
}

bool Locator::avoids(const Path& path) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(path) || (m_impl != nullptr && m_impl->refused))
        return false;                            // refused
    if (m_impl == nullptr || !m_impl->isRegion)
        return true;
    return !detail::sidesWithTable(m_impl->table, m_impl->region.empty(), m_impl->region.bounds(),
                                   path, Options(), detail::kKindInside).inside;
}

} // namespace camclip
