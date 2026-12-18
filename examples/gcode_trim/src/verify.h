// G-code Trim: headless check of a trimmed program. SPDX-License-Identifier: MIT
#pragma once

#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "gcode.h"
#include "trim.h"

namespace gt {

struct VerifyReport {
    bool   ok = false;
    double allowance = 0.0;        // rounding allowance of the output (2 units of the last decimal)
    int    outCutMoves = 0;        // XY feed moves at cutting depth in the re-parsed output
    int    outArcs = 0, outLines = 0;
    int    exact = 0;              // of those, on the kept side by CamClip's exact predicate
    int    withinRounding = 0;     // on the wrong side by no more than the allowance
    int    wrongSide = 0;          // beyond the allowance: a failure
    double worstWrongSide = 0.0;   // largest distance to the boundary on the wrong side
    double lengthIdentity = 0.0;   // |kept + removed - cut| / cut (arc length parameters)
    double geomIdentity = 0.0;     // the same with length() of the pieces
    double outKeptLength = 0.0;    // kept cut length measured in the re-parsed output
    double outLengthDiff = 0.0;    // relative difference to Stats::keptLength
    int    sequences = 0;          // retract / rapid / plunge (or rejoin) sequences
    int    sequencesBad = 0;
    int    insertedRapids = 0;
    int    rapidsBelowSafe = 0;    // inserted rapids not at safe Z: a failure
    std::vector<std::string> failures;
};

VerifyReport verifyTrim(const Program& original, const TrimResult& result,
                        const camclip::Region& region, const Settings& s);

std::string reportText(const VerifyReport& v);

} // namespace gt
