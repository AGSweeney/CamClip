// CamClip v1. SPDX-License-Identifier: MIT
//
// Captured cases: a line-oriented text format in which any call can be
// saved and replayed.
//
//   camclip-case 1
//   # a comment
//   op offset delta -3.0 join round safe 1 eps 0
//   path closed
//   v 0 0 0 tag 1 0 -1
//   v 10 0 0.41421356237309503 tag 1 1 -1
//   v 12 2 0 tag 1 2 -1
//   end
//   expect status ok loops 1 area 87.25 tol 1e-6
//
// Grammar, one record per line, fields separated by blanks:
//
//   camclip-case <version>                     first record; the version is 1
//   op <name> { <key> <value> }                exactly one; the operation and its arguments
//   path closed|open [ operand <n> ]           starts a path; operand 0 if not given
//   v <x> <y> <bulge> [ tag <path> <seg> <user> ] [ kind <kind> ] [ flags <n> ]
//   end                                        ends the path
//   expect { <key> <value> }                   at most one; see runCcl()
//
// <kind> is source, offset, join, cap, sweepshape, sweeppath, sweepenvelope or generated.
// Numbers are written with 17 significant digits (%.17g), so a case reproduces bit for bit.
// Infinities are inf and -inf. A NaN is nan or -nan (the quiet NaN without payload, of either
// sign) or nan:<16 hexadecimal digits>, the 64 bits of any other NaN.
//
// An operation is replayed by a runner registered under its name. The runners live in
// tests/ccl/op_<module>.cpp, one file per module that owns operations, and are linked into
// tools/ccl_run. The runner "echo" is built in: it calls nothing and reports the counts of
// its input, which makes the format itself testable.
#pragma once

#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "camclip/options.h"
#include "camclip/types.h"

namespace camclip {
namespace test {

using CclArgs = std::vector<std::pair<std::string, std::string>>;

struct CclPath {
    Path path;
    int  operand = 0;
};

struct CclCase {
    std::string          op;
    CclArgs              args;
    std::vector<CclPath> paths;
    bool                 hasExpect = false;
    CclArgs              expect;
    std::vector<std::string> comments;       // without the leading "# "

    // Arguments of the op record.
    bool        has(const std::string& key) const;
    std::string text(const std::string& key, const std::string& fallback = std::string()) const;
    double      number(const std::string& key, double fallback = 0.0) const;
    long        integer(const std::string& key, long fallback = 0) const;
    void        set(const std::string& key, const std::string& value);
    void        set(const std::string& key, double value);
    void        expectText(const std::string& key, const std::string& value);
    void        expectNumber(const std::string& key, double value);

    void  add(const Path& path, int operand = 0);
    void  add(const Paths& paths, int operand = 0);
    Paths operand(int n) const;              // the paths of one operand, in file order
};

// 17 significant digits, as %.17g: reads back as the same double, bit for bit. That holds
// for every bit pattern: see above for how a NaN is written.
std::string cclNumber(double value);
bool        cclParseNumber(const std::string& text, double& value);

const char* cclStatusName(Status status);    // ok, repaired, fallback, invalid
const char* cclKindName(SegKind kind);

bool        readCcl(const std::string& text, CclCase& out, std::string* error);
bool        readCclFile(const std::string& fileName, CclCase& out, std::string* error);
std::string writeCcl(const CclCase& c);
bool        writeCclFile(const std::string& fileName, const CclCase& c, std::string* error);
// <source tree>/tests/data/cases, where a failing random case writes its input.
std::string cclCaseDir();

// What a runner reports: the status of the operation and any measured numbers (loops, area,
// length, pieces, ...).
struct CclOutcome {
    std::string                   status;    // empty: the operation has no status
    std::map<std::string, double> value;     // measures: compared within tol
    std::set<std::string>         counts;    // the keys of value that are counts: compared exactly
    void setStatus(Status s) { status = cclStatusName(s); }
    // A count (loops, paths, pieces, ...): a whole number, never compared within a tolerance.
    void setCount(const std::string& key, long n)
    {
        value[key] = static_cast<double>(n);
        counts.insert(key);
    }
};

// Replays one case. Returns false with a message if the case cannot be run as written (an
// argument is missing, an operand has the wrong kind of path).
using CclRunner = bool (*)(const CclCase& c, CclOutcome& out, std::string& error);

void                     registerCclOp(const std::string& name, CclRunner runner);
CclRunner                findCclOp(const std::string& name);
std::vector<std::string> cclOpNames();

struct CclOpRegistrar {
    CclOpRegistrar(const char* name, CclRunner runner) { registerCclOp(name, runner); }
};

// Runs the case and compares the outcome with its expect record: "status" must be equal as
// text; every other key except "tol" must be reported by the runner. A count (reported with
// setCount) must equal the expected number, which must be a whole number; any other value
// must be within tol of it. tol is 0 if not given and must be finite and not negative. Without
// an expect record the case passes if it runs. A case whose operation has no runner fails.
// message receives one line of explanation.
bool runCcl(const CclCase& c, std::string& message);

} // namespace test
} // namespace camclip
