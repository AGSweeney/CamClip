// CamClip v1. SPDX-License-Identifier: MIT
//
// The captured-case format of tests/support/ccl.cpp.
//
//   C0.1  a double written with 17 significant digits reads back with the same bits
//   C0.2  a whole case written and read again is the same case, and writes the same text
//
// Also: the example of the format reads as written, every malformed record is refused with
// its line number, and the comparison of an outcome with the expect record.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>

#include "ccl.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;

namespace {

bool sameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof a) == 0;
}

double fromBits(std::uint64_t bits)
{
    double d = 0.0;
    std::memcpy(&d, &bits, sizeof d);
    return d;
}

const char* const kExample = "camclip-case 1\n"
                             "op offset delta -3.0 join round safe 1 eps 0\n"
                             "path closed\n"
                             "v 0 0 0 tag 1 0 -1\n"
                             "v 10 0 0.41421356237309503 tag 1 1 -1\n"
                             "v 12 2 0 tag 1 2 -1\n"
                             "end\n"
                             "expect status ok loops 1 area 87.25 tol 1e-6\n";

void designExample()
{
    CclCase c;
    std::string error;
    CHECK_MSG(readCcl(kExample, c, &error), error);
    CHECK(c.op == "offset");
    CHECK(c.args.size() == 4 && c.has("delta") && !c.has("radius"));
    CHECK(c.number("delta") == -3.0 && c.text("join") == "round" && c.integer("safe") == 1);
    CHECK(c.number("eps", 5.0) == 0.0 && c.number("missing", 5.0) == 5.0);
    CHECK(c.text("missing", "x") == "x" && c.integer("missing", 9) == 9);
    CHECK(c.number("join", 7.0) == 7.0);                     // not a number: the fallback
    CHECK(c.paths.size() == 1 && c.paths[0].operand == 0 && c.paths[0].path.closed);
    const Path& p = c.paths[0].path;
    CHECK(p.v.size() == 3);
    CHECK(p.v[1].p.x == 10.0 && p.v[1].p.y == 0.0 && p.v[1].bulge == 0.41421356237309503);
    CHECK(p.v[1].tag.path == 1 && p.v[1].tag.seg == 1 && p.v[1].tag.user == -1);
    CHECK(p.v[2].p.x == 12.0 && p.v[2].p.y == 2.0 && p.v[2].tag.seg == 2);
    CHECK(p.v[0].tag.kind == SegKind::Source && p.v[0].tag.flags == 0);
    CHECK(c.hasExpect && c.expect.size() == 4);
    CHECK(c.expect[0].first == "status" && c.expect[0].second == "ok");
    CHECK(c.expect[2].first == "area" && c.expect[2].second == "87.25");
    CHECK(c.operand(0).size() == 1 && c.operand(1).empty());
    // Written back, the example differs only in how "-3.0" was spelled, which is kept.
    CHECK(writeCcl(c) == kExample);
    // CRLF line ends, blank lines, comments and extra blanks read the same.
    std::string messy = "# first\r\n\r\n";
    for (const char* q = kExample; *q; ++q) {
        if (*q == '\n')
            messy += "  \r\n";
        else if (*q == ' ')
            messy += " \t ";
        else
            messy += *q;
    }
    CclCase m;
    CHECK_MSG(readCcl(messy, m, &error), error);
    CHECK(m.comments.size() == 1 && m.comments[0] == "first");
    m.comments.clear();
    CHECK(writeCcl(m) == kExample);
}

void numbers(std::uint64_t seed, long count)
{
    // The text is that of %.17g.
    CHECK(cclNumber(0.0) == "0" && cclNumber(10.0) == "10" && cclNumber(-3.0) == "-3");
    CHECK(cclNumber(87.25) == "87.25" && cclNumber(0.1) == "0.10000000000000001");
    // tan(pi / 8) as x86's libm gives it, written out (Apple's tan is one unit above; the check is of
    // the text, not of tan).
    CHECK(cclNumber(0x1.a827999fcef32p-2) == "0.41421356237309503");
    CHECK(cclNumber(1e-6) == "9.9999999999999995e-07" && cclNumber(1e22) == "1e+22");
    CHECK(cclNumber(-0.0) == "-0");
    double v = 0.0;
    CHECK(cclParseNumber("1e-6", v) && v == 1e-6);
    CHECK(cclParseNumber("+2.5", v) && v == 2.5);
    CHECK(cclParseNumber("-0", v) && v == 0.0 && std::signbit(v));
    CHECK(cclParseNumber("inf", v) && std::isinf(v) && v > 0.0);
    CHECK(cclParseNumber("-inf", v) && std::isinf(v) && v < 0.0);
    CHECK(cclParseNumber("nan", v) && std::isnan(v));
    CHECK(!cclParseNumber("", v) && !cclParseNumber("1.5x", v) && !cclParseNumber("abc", v));
    CHECK(!cclParseNumber("1,5", v) && !cclParseNumber(" 1", v));
    // Non-finite values survive as what they are (an InvalidInput case can be captured).
    CHECK(cclParseNumber(cclNumber(std::numeric_limits<double>::infinity()), v) && std::isinf(v) && v > 0);
    CHECK(cclParseNumber(cclNumber(-std::numeric_limits<double>::infinity()), v) && std::isinf(v) && v < 0);
    CHECK(cclParseNumber(cclNumber(std::numeric_limits<double>::quiet_NaN()), v) && std::isnan(v));

    // A NaN keeps its sign and its payload: the two plain ones are words, any other is
    // written as its bits.
    CHECK(cclNumber(fromBits(0x7FF8000000000000ull)) == "nan");
    CHECK(cclNumber(fromBits(0xFFF8000000000000ull)) == "-nan");
    CHECK(cclNumber(fromBits(0x7FF8000000000001ull)) == "nan:7ff8000000000001");
    CHECK(cclNumber(fromBits(0x7FF4000000000000ull)) == "nan:7ff4000000000000");
    CHECK(cclNumber(fromBits(0xFFF0000000000001ull)) == "nan:fff0000000000001");
    const std::uint64_t nans[] = {0x7FF8000000000000ull, 0xFFF8000000000000ull, 0x7FF8000000000001ull,
                                  0x7FF4000000000000ull, 0x7FF0000000000001ull, 0xFFFFFFFFFFFFFFFFull,
                                  0x7FFFFFFFFFFFFFFFull, 0xFFF0000000000001ull, 0x7FF00000DEADBEEFull};
    for (std::uint64_t bits : nans) {
        double back = 0.0;
        const bool ok = cclParseNumber(cclNumber(fromBits(bits)), back);
        GUARANTEE("C0.1 numbers that do not read back bit for bit",
                  ok && sameBits(fromBits(bits), back) ? 0.0 : 1.0, 0.0);
    }
    CHECK(cclParseNumber("nan", v) && sameBits(v, fromBits(0x7FF8000000000000ull)));
    CHECK(cclParseNumber("-nan", v) && sameBits(v, fromBits(0xFFF8000000000000ull)));
    // Bits that are not a NaN, or not 16 digits, are not a number.
    CHECK(!cclParseNumber("nan:3ff0000000000000", v) && !cclParseNumber("nan:7ff0000000000000", v));
    CHECK(!cclParseNumber("nan:7ff8", v) && !cclParseNumber("nan:", v));
    CHECK(!cclParseNumber("nan:7ff80000000000010", v) && !cclParseNumber("nan:7ff800000000000g", v));
    CHECK(!cclParseNumber("nan:-ff8000000000001", v) && !cclParseNumber("-nan:7ff8000000000001", v));
    {
        // Through a whole case: a vertex with NaNs of both kinds is the same after write and read.
        CclCase c;
        c.op = "echo";
        Path p;
        Vertex a;
        a.p.x = fromBits(0x7FF4000000000123ull);
        a.p.y = fromBits(0xFFF8000000000000ull);
        a.bulge = fromBits(0xFFFABCDEF0123456ull);
        p.v.push_back(a);
        c.add(p);
        CclCase back;
        std::string error;
        CHECK_MSG(readCcl(writeCcl(c), back, &error), error);
        CHECK(back.paths.size() == 1 && back.paths[0].path.v.size() == 1);
        if (back.paths.size() == 1 && back.paths[0].path.v.size() == 1) {
            const Vertex& b = back.paths[0].path.v[0];
            CHECK(sameBits(a.p.x, b.p.x) && sameBits(a.p.y, b.p.y) && sameBits(a.bulge, b.bulge));
        }
    }

    const double edge[] = {0.0,
                           -0.0,
                           1.0,
                           std::numeric_limits<double>::min(),
                           std::numeric_limits<double>::denorm_min(),
                           std::numeric_limits<double>::max(),
                           -std::numeric_limits<double>::max(),
                           std::numeric_limits<double>::epsilon(),
                           std::nextafter(1.0, 2.0),
                           std::nextafter(1.0, 0.0),
                           0.1,
                           1.0 / 3.0,
                           2.2250738585072011e-308,
                           5e-324,
                           9007199254740993.0,
                           1e23,
                           8.41e21};
    for (double d : edge) {
        double back = 1.0;
        const bool ok = cclParseNumber(cclNumber(d), back);
        GUARANTEE("C0.1 numbers that do not read back bit for bit", ok && sameBits(d, back) ? 0.0 : 1.0,
                  0.0);
    }
    Rng rng(seed);
    for (long i = 0; i < count; ++i) {
        // Any bit pattern: all exponents, subnormals, both signs, and every eighth one an
        // infinity or a NaN with a random payload (quiet or signalling).
        std::uint64_t bits = rng.next();
        if (i % 8 == 7)
            bits |= 0x7FF0000000000000ull;
        if (i % 64 == 63)
            bits &= 0xFFF0000000000000ull;                       // an infinity
        const double d = fromBits(bits);
        double back = 0.0;
        const std::string text = cclNumber(d);
        const bool ok = cclParseNumber(text, back);
        GUARANTEE("C0.1 numbers that do not read back bit for bit", ok && sameBits(d, back) ? 0.0 : 1.0,
                  0.0);
        if (!std::isfinite(d)) {
            // One field: no blank in it, so that it is one field of a record.
            GUARANTEE("C0.1 non-finite numbers whose text is not one field",
                      text.find_first_of(" \t\r\n") == std::string::npos && !text.empty() ? 0.0 : 1.0, 0.0);
            continue;
        }
        // And the text is what the C library prints for %.17g.
        if (i < 20000) {
            char buf[64];
            std::snprintf(buf, sizeof buf, "%.17g", d);
            GUARANTEE("C0.1 texts that differ from %.17g", text == buf ? 0.0 : 1.0, 0.0);
        }
    }
}

double differences(const CclCase& a, const CclCase& b)
{
    double n = 0.0;
    if (a.op != b.op || a.args != b.args || a.hasExpect != b.hasExpect || a.expect != b.expect
        || a.comments != b.comments)
        n += 1.0;
    if (a.paths.size() != b.paths.size())
        return n + 1.0;
    for (std::size_t i = 0; i < a.paths.size(); ++i) {
        const Path& p = a.paths[i].path;
        const Path& q = b.paths[i].path;
        if (a.paths[i].operand != b.paths[i].operand || p.closed != q.closed || p.v.size() != q.v.size()) {
            n += 1.0;
            continue;
        }
        for (std::size_t k = 0; k < p.v.size(); ++k) {
            const Vertex& u = p.v[k];
            const Vertex& w = q.v[k];
            if (!sameBits(u.p.x, w.p.x) || !sameBits(u.p.y, w.p.y) || !sameBits(u.bulge, w.bulge))
                n += 1.0;
            if (u.tag.path != w.tag.path || u.tag.seg != w.tag.seg || u.tag.user != w.tag.user
                || u.tag.kind != w.tag.kind || u.tag.flags != w.tag.flags)
                n += 1.0;
        }
    }
    return n;
}

CclCase randomCase(Rng& rng)
{
    CclCase c;
    c.op = rng.coin() ? "boolean" : "offset";
    c.set("delta", std::ldexp(rng.uniform(-1.0, 1.0), rng.range(-30, 30)));
    c.set("join", std::string(rng.coin() ? "round" : "miter"));
    c.set("eps", 0.0);
    if (rng.coin())
        c.comments.push_back("seed " + std::to_string(rng.range(0, 1000000)));
    const int paths = rng.range(0, 5);
    Box box;
    box.xmin = -1e3;
    box.ymin = -1e-3;
    box.xmax = 1e3;
    box.ymax = 1e-3;
    for (int i = 0; i < paths; ++i) {
        Path p = rng.coin() ? randomCrossingLoop(rng, rng.range(0, 12), box, 0.5)
                            : randomOpenPath(rng, rng.range(0, 12), box, 0.5);
        for (Vertex& v : p.v) {
            if (rng.coin(0.1))
                v.p.x = fromBits(rng.next() & 0x7FEFFFFFFFFFFFFFull);      // any finite positive
            if (rng.coin(0.05))
                v.p.y = -0.0;
            v.tag.path = rng.range(-1, 100000);
            v.tag.seg = rng.range(-1, 2000000000);
            v.tag.user = rng.coin() ? -1 : rng.range(-2000000000, 2000000000);
            v.tag.kind = static_cast<SegKind>(rng.range(0, 7));
            v.tag.flags = static_cast<std::uint8_t>(rng.coin(0.8) ? 0 : rng.range(1, 255));
        }
        c.add(p, rng.range(0, 1));
    }
    if (rng.coin(0.7)) {
        c.expectText("status", cclStatusName(static_cast<Status>(rng.range(0, 3))));
        c.expectNumber("area", rng.uniform(-1e6, 1e6));
        c.expectNumber("tol", 1e-9);
    }
    return c;
}

void roundTrip(std::uint64_t seed, long count)
{
    Rng master(seed ^ 0xCC1);
    for (long i = 0; i < count; ++i) {
        Rng rng = master.fork(static_cast<std::uint64_t>(i));
        const CclCase c = randomCase(rng);
        const std::string text = writeCcl(c);
        CclCase back;
        std::string error;
        const bool ok = readCcl(text, back, &error);
        if (!ok)
            CHECK_MSG(false, error + "\n" + text);
        GUARANTEE("C0.2 differences after write and read", ok ? differences(c, back) : 1.0, 0.0);
        GUARANTEE("C0.2 text changes when written again", ok && writeCcl(back) == text ? 0.0 : 1.0, 0.0);
    }

    // Through a file, with every kind and status name.
    CclCase c;
    c.op = "echo";
    c.set("eps", 1e-7);
    for (int k = 0; k < 8; ++k) {
        Path p = genCircle(Point(), 1.0 + k);
        p.v[0].tag.kind = static_cast<SegKind>(k);
        p.v[1].tag.flags = Tag::Shared;
        c.add(p, k % 2);
        CclCase one;
        std::string error;
        CHECK(readCcl(std::string("camclip-case 1\nop x\npath open\nv 0 0 0 kind ") + cclKindName(p.v[0].tag.kind)
                          + "\nend\n",
                      one, &error));
        CHECK(one.paths.size() == 1 && one.paths[0].path.v[0].tag.kind == static_cast<SegKind>(k));
    }
    CHECK(std::string(cclStatusName(Status::Ok)) == "ok");
    CHECK(std::string(cclStatusName(Status::Repaired)) == "repaired");
    CHECK(std::string(cclStatusName(Status::Fallback)) == "fallback");
    CHECK(std::string(cclStatusName(Status::InvalidInput)) == "invalid");
    CHECK(c.operand(0).size() == 4 && c.operand(1).size() == 4 && c.operand(2).empty());
    const std::string file = "t_ccl_roundtrip.ccl";
    std::string error;
    CHECK_MSG(writeCclFile(file, c, &error), error);
    CclCase back;
    CHECK_MSG(readCclFile(file, back, &error), error);
    CHECK(differences(c, back) == 0.0);
    std::remove(file.c_str());
    CHECK(!readCclFile("no/such/dir/x.ccl", back, &error) && !error.empty());
    CHECK(!writeCclFile("no/such/dir/x.ccl", c, &error));
    CHECK(cclCaseDir() == std::string(sourceDir()) + "/tests/data/cases");
}

void refused()
{
    struct Bad {
        const char* text;
        const char* line;      // the line number the message must name
    };
    const Bad bad[] = {
        {"", "line 1"},
        {"op echo\n", "line 1"},                                         // no header
        {"camclip-case 2\nop echo\n", "line 1"},                         // another version
        {"camclip-case\nop echo\n", "line 1"},
        {"camclip-case 1\n", "line 2"},                                  // no op
        {"camclip-case 1\nop\n", "line 2"},
        {"camclip-case 1\nop echo delta\n", "line 2"},                   // a key without a value
        {"camclip-case 1\nop echo\nop echo\n", "line 3"},                // two ops
        {"camclip-case 1\nop echo\nv 0 0 0\n", "line 3"},                // a vertex outside a path
        {"camclip-case 1\nop echo\nend\n", "line 3"},
        {"camclip-case 1\nop echo\npath round\nend\n", "line 3"},
        {"camclip-case 1\nop echo\npath closed operand\nend\n", "line 3"},
        {"camclip-case 1\nop echo\npath closed operand -1\nend\n", "line 3"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0\nend\n", "line 4"},        // no bulge
        {"camclip-case 1\nop echo\npath closed\nv 0 zero 0\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0 tag 1 2\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0 tag 1 2 x\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0 kind fillet\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0 flags 256\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0 colour 3\nend\n", "line 4"},
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0\npath open\nend\n", "line 5"},   // nested
        {"camclip-case 1\nop echo\npath closed\nv 0 0 0\n", "line 5"},           // no end
        {"camclip-case 1\nop echo\npath closed\nend extra\n", "line 4"},
        {"camclip-case 1\nop echo\nexpect status\n", "line 3"},
        {"camclip-case 1\nop echo\nexpect status ok\nexpect loops 1\n", "line 4"},
        {"camclip-case 1\nop echo\nresult 3\n", "line 3"},
    };
    for (const Bad& b : bad) {
        CclCase c;
        std::string error;
        const bool ok = readCcl(b.text, c, &error);
        CHECK_MSG(!ok, std::string("accepted: ") + b.text);
        CHECK_MSG(error.compare(0, std::strlen(b.line), b.line) == 0,
                  std::string("message \"") + error + "\" for: " + b.text);
    }
}

bool runForty(const CclCase&, CclOutcome& out, std::string&)
{
    out.setStatus(Status::Repaired);
    out.value["area"] = 40.0;
    return true;
}

bool runNothing(const CclCase& c, CclOutcome&, std::string& error)
{
    error = "no delta in " + c.op;
    return false;
}

void running()
{
    registerCclOp("forty", runForty);
    registerCclOp("nothing", runNothing);
    const std::vector<std::string> names = cclOpNames();
    bool echo = false, forty = false;
    for (const std::string& n : names) {
        echo = echo || n == "echo";
        forty = forty || n == "forty";
    }
    CHECK(echo && forty);                                    // echo is built in
    CHECK(findCclOp("forty") == runForty && findCclOp("unknown") == nullptr);

    auto run = [](const std::string& text, std::string& message) {
        CclCase c;
        std::string error;
        if (!readCcl("camclip-case 1\n" + text, c, &error)) {
            message = "unreadable: " + error;
            return false;
        }
        return runCcl(c, message);
    };
    std::string m;
    CHECK_MSG(run("op forty\nexpect status repaired area 40\n", m), m);
    CHECK_MSG(run("op forty\nexpect area 40.0000005 tol 1e-6\n", m), m);
    CHECK_MSG(run("op forty\n", m), m);                      // nothing expected: it only has to run
    CHECK(!run("op forty\nexpect area 40.0000005\n", m));    // tol is 0 unless given
    CHECK(m.find("area") != std::string::npos);
    CHECK(!run("op forty\nexpect area 40.00001 tol 1e-6\n", m));
    CHECK(!run("op forty\nexpect status ok area 40\n", m) && m.find("repaired") != std::string::npos);
    CHECK(!run("op forty\nexpect loops 1\n", m) && m.find("loops") != std::string::npos);
    CHECK(!run("op forty\nexpect area forty\n", m));
    CHECK(!run("op forty\nexpect area 40 tol -1\n", m));
    CHECK(!run("op forty\nexpect area nan tol 1\n", m));     // NaN is never within a tolerance
    // A tolerance that is not finite would make every expectation pass: it is refused.
    CHECK(!run("op forty\nexpect area 40 tol inf\n", m) && m.find("tol") != std::string::npos);
    CHECK(!run("op forty\nexpect area 99 tol inf\n", m) && m.find("tol") != std::string::npos);
    CHECK(!run("op forty\nexpect area 40 tol nan\n", m) && m.find("tol") != std::string::npos);
    CHECK(!run("op echo\npath open\nv 0 0 0\nv 1 0 0\nend\nexpect paths 99 tol inf\n", m));
    // A count is met exactly, whatever the tolerance, and is expected as a whole number.
    const std::string onePath = "op echo\npath open\nv 0 0 0\nv 1 0 0\nend\n";
    CHECK_MSG(run(onePath + "expect paths 1 tol 0.5\n", m), m);
    CHECK_MSG(run(onePath + "expect paths 1.0 vertices 2 segments 1 open 1 loops 0\n", m), m);
    CHECK(!run(onePath + "expect paths 1.4 tol 0.5\n", m) && m.find("paths") != std::string::npos);
    CHECK(!run(onePath + "expect paths 2 tol 5\n", m) && m.find("paths") != std::string::npos);
    CHECK(!run(onePath + "expect vertices 2.0000001 tol 1e-3\n", m));
    CHECK(!run(onePath + "expect segments inf\n", m) && !run(onePath + "expect segments nan\n", m));
    // A measure reported beside a count still takes the tolerance.
    registerCclOp("mixed", [](const CclCase&, CclOutcome& out, std::string&) {
        out.setCount("loops", 3);
        out.value["area"] = 2.5;
        return true;
    });
    CHECK_MSG(run("op mixed\nexpect loops 3 area 2.6 tol 0.2\n", m), m);
    CHECK(!run("op mixed\nexpect loops 3.1 area 2.6 tol 0.2\n", m) && m.find("loops") != std::string::npos);
    CHECK(!run("op mixed\nexpect loops 3 area 2.8 tol 0.2\n", m) && m.find("area") != std::string::npos);
    CHECK(!run("op nothing\n", m) && m.find("no delta in nothing") != std::string::npos);
    // An operation without a runner fails: a captured case is never skipped silently.
    CHECK(!run("op offset delta 1\n", m) && m.find("no runner") != std::string::npos);

    // The built-in echo.
    CHECK_MSG(run("op echo\npath closed\nv 0 0 0\nv 1 0 0\nv 0 1 0\nend\npath open operand 1\nv 0 0 1\nv 2 0 0\nend\n"
                  "expect status ok paths 2 loops 1 open 1 vertices 5 segments 4 operands 2\n",
                  m),
              m);
    CHECK(!run("op echo\npath closed\nv 0 0 0\nv 1 0 0\nv 0 1 0\nend\nexpect loops 2\n", m));
    CHECK_MSG(run("op echo\npath closed\nv 0 inf 0\nend\nexpect status invalid\n", m), m);
    CHECK_MSG(run("op echo\nexpect status ok paths 0 operands 0\n", m), m);
    // The case in the repository.
    CclCase c;
    std::string error;
    const std::string file = cclCaseDir() + "/000_format.ccl";
    CHECK_MSG(readCclFile(file, c, &error), error);
    CHECK_MSG(runCcl(c, m), m);
    CHECK(c.paths.size() == 3 && c.paths[1].path.v[1].tag.kind == SegKind::Offset
          && c.paths[1].path.v[1].tag.flags == 1 && c.paths[1].path.v[1].tag.user == 42);
    CHECK(c.paths[2].path.v[1].p.x == std::numeric_limits<double>::max()
          && c.paths[2].path.v[1].p.y == std::numeric_limits<double>::denorm_min()
          && c.paths[2].path.v[0].p.y == -std::numeric_limits<double>::min());
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 200000);
    designExample();
    numbers(args.seed, args.count);
    roundTrip(args.seed, args.count / 100);
    refused();
    running();
    return finish();
}
