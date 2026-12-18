// CamClip v1. SPDX-License-Identifier: MIT

#include "ccl.h"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>

#include "gen.h"
#include "parse_double.h"

namespace camclip {
namespace test {

namespace {

std::vector<std::string> fields(const std::string& line)
{
    std::vector<std::string> out;
    std::size_t i = 0;
    const std::size_t n = line.size();
    while (i < n) {
        while (i < n && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r'))
            ++i;
        std::size_t j = i;
        while (j < n && line[j] != ' ' && line[j] != '\t' && line[j] != '\r')
            ++j;
        if (j > i)
            out.push_back(line.substr(i, j - i));
        i = j;
    }
    return out;
}

bool parseLong(const std::string& s, long& out)
{
    const char* first = s.data();
    const char* last = s.data() + s.size();
    if (first != last && *first == '+')
        ++first;
    const std::from_chars_result r = std::from_chars(first, last, out);
    return r.ec == std::errc() && r.ptr == last;
}

const char* const kKindNames[] = {"source",     "offset",    "join",          "cap",
                                  "sweepshape", "sweeppath", "sweepenvelope", "generated"};

bool parseKind(const std::string& s, SegKind& out)
{
    for (int i = 0; i < 8; ++i) {
        if (s == kKindNames[i]) {
            out = static_cast<SegKind>(i);
            return true;
        }
    }
    return false;
}

const std::string* find(const CclArgs& args, const std::string& key)
{
    for (const auto& kv : args)
        if (kv.first == key)
            return &kv.second;
    return nullptr;
}

void put(CclArgs& args, const std::string& key, const std::string& value)
{
    for (auto& kv : args) {
        if (kv.first == key) {
            kv.second = value;
            return;
        }
    }
    args.emplace_back(key, value);
}

bool pairsFrom(const std::vector<std::string>& f, std::size_t first, CclArgs& out)
{
    if ((f.size() - first) % 2 != 0)
        return false;
    for (std::size_t i = first; i + 1 < f.size(); i += 2)
        out.emplace_back(f[i], f[i + 1]);
    return true;
}

std::map<std::string, CclRunner>& registry()
{
    static std::map<std::string, CclRunner> r;
    return r;
}

// The built-in runner: no library call, the counts of the input.
bool runEcho(const CclCase& c, CclOutcome& out, std::string&)
{
    long closed = 0, open = 0, vertices = 0, segments = 0;
    int operands = 0;
    bool finite = true;
    for (const CclPath& p : c.paths) {
        const std::size_t n = p.path.v.size();
        (p.path.closed ? closed : open) += 1;
        vertices += static_cast<long>(n);
        if (n > 0)
            segments += static_cast<long>(p.path.closed ? n : n - 1);
        if (p.operand + 1 > operands)
            operands = p.operand + 1;
        for (const Vertex& v : p.path.v)
            if (!std::isfinite(v.p.x) || !std::isfinite(v.p.y) || !std::isfinite(v.bulge))
                finite = false;
    }
    out.setStatus(finite ? Status::Ok : Status::InvalidInput);
    out.setCount("paths", closed + open);
    out.setCount("loops", closed);
    out.setCount("open", open);
    out.setCount("vertices", vertices);
    out.setCount("segments", segments);
    out.setCount("operands", operands);
    return true;
}

const CclOpRegistrar kEcho("echo", runEcho);

} // namespace

// ------------------------------------------------------------------------------- CclCase

bool CclCase::has(const std::string& key) const
{
    return find(args, key) != nullptr;
}

std::string CclCase::text(const std::string& key, const std::string& fallback) const
{
    const std::string* v = find(args, key);
    return v ? *v : fallback;
}

double CclCase::number(const std::string& key, double fallback) const
{
    const std::string* v = find(args, key);
    double d = 0.0;
    return v && cclParseNumber(*v, d) ? d : fallback;
}

long CclCase::integer(const std::string& key, long fallback) const
{
    const std::string* v = find(args, key);
    long d = 0;
    return v && parseLong(*v, d) ? d : fallback;
}

void CclCase::set(const std::string& key, const std::string& value)
{
    put(args, key, value);
}

void CclCase::set(const std::string& key, double value)
{
    put(args, key, cclNumber(value));
}

void CclCase::expectText(const std::string& key, const std::string& value)
{
    hasExpect = true;
    put(expect, key, value);
}

void CclCase::expectNumber(const std::string& key, double value)
{
    hasExpect = true;
    put(expect, key, cclNumber(value));
}

void CclCase::add(const Path& path, int operand_)
{
    CclPath p;
    p.path = path;
    p.operand = operand_;
    paths.push_back(p);
}

void CclCase::add(const Paths& list, int operand_)
{
    for (const Path& p : list)
        add(p, operand_);
}

Paths CclCase::operand(int n) const
{
    Paths out;
    for (const CclPath& p : paths)
        if (p.operand == n)
            out.push_back(p.path);
    return out;
}

// ------------------------------------------------------------------------------- numbers

namespace {

// The two NaNs that are written as plain words: the quiet NaN without payload, of each sign.
const std::uint64_t kNan = 0x7FF8000000000000ull;
const std::uint64_t kMinusNan = 0xFFF8000000000000ull;

std::uint64_t bitsOf(double value)
{
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    return bits;
}

double fromBits(std::uint64_t bits)
{
    double value = 0.0;
    std::memcpy(&value, &bits, sizeof value);
    return value;
}

} // namespace

std::string cclNumber(double value)
{
    char buf[64];
    if (std::isnan(value)) {
        // A decimal text cannot carry the sign and payload of a NaN, and what a C library
        // prints for one differs between libraries. The two plain NaNs are words; any other
        // is its 64 bits in hexadecimal, so that every double reads back bit for bit.
        const std::uint64_t bits = bitsOf(value);
        if (bits == kNan)
            return "nan";
        if (bits == kMinusNan)
            return "-nan";
        const std::to_chars_result r = std::to_chars(buf, buf + sizeof buf, bits, 16);
        const std::string hex(buf, r.ptr);
        return "nan:" + std::string(16 - hex.size(), '0') + hex;
    }
    const std::to_chars_result r =
        std::to_chars(buf, buf + sizeof buf, value, std::chars_format::general, 17);
    return std::string(buf, r.ptr);
}

bool cclParseNumber(const std::string& text, double& value)
{
    if (text == "nan" || text == "+nan") {
        value = fromBits(kNan);
        return true;
    }
    if (text == "-nan") {
        value = fromBits(kMinusNan);
        return true;
    }
    if (text.compare(0, 4, "nan:") == 0) {
        // Exactly 16 hexadecimal digits that are the bits of a NaN.
        std::uint64_t bits = 0;
        const char* first = text.data() + 4;
        const char* last = text.data() + text.size();
        if (last - first != 16)
            return false;
        const std::from_chars_result r = std::from_chars(first, last, bits, 16);
        if (r.ec != std::errc() || r.ptr != last || !std::isnan(fromBits(bits)))
            return false;
        value = fromBits(bits);
        return true;
    }
    const char* first = text.data();
    const char* last = text.data() + text.size();
    if (first != last && *first == '+')
        ++first;
    if (!parseDoubleField(first, last, value))
        return false;
    // Any other spelling of a NaN that the library accepts is the plain one of its sign.
    if (std::isnan(value))
        value = fromBits(std::signbit(value) ? kMinusNan : kNan);
    return true;
}

const char* cclStatusName(Status status)
{
    switch (status) {
    case Status::Ok: return "ok";
    case Status::Repaired: return "repaired";
    case Status::Fallback: return "fallback";
    case Status::InvalidInput: return "invalid";
    }
    return "unknown";
}

const char* cclKindName(SegKind kind)
{
    const int i = static_cast<int>(kind);
    return i >= 0 && i < 8 ? kKindNames[i] : "unknown";
}

// ------------------------------------------------------------------------- read and write

bool readCcl(const std::string& text, CclCase& out, std::string* error)
{
    out = CclCase();
    int lineNo = 0;
    auto fail = [&](const std::string& why) {
        if (error)
            *error = "line " + std::to_string(lineNo) + ": " + why;
        return false;
    };
    bool header = false, haveOp = false, inPath = false;
    std::size_t pos = 0;
    while (pos < text.size()) {
        const std::size_t nl = text.find('\n', pos);
        const std::size_t end = nl == std::string::npos ? text.size() : nl;
        const std::string line = text.substr(pos, end - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        ++lineNo;
        const std::vector<std::string> f = fields(line);
        if (f.empty())
            continue;
        if (f[0][0] == '#') {
            std::size_t a = line.find('#') + 1;
            if (a < line.size() && line[a] == ' ')
                ++a;
            std::size_t b = line.size();
            while (b > a && (line[b - 1] == '\r' || line[b - 1] == ' ' || line[b - 1] == '\t'))
                --b;
            out.comments.push_back(line.substr(a, b - a));
            continue;
        }
        if (!header) {
            long version = 0;
            if (f[0] != "camclip-case" || f.size() != 2 || !parseLong(f[1], version))
                return fail("expected \"camclip-case 1\"");
            if (version != 1)
                return fail("version " + f[1] + " is not supported");
            header = true;
            continue;
        }
        if (inPath) {
            if (f[0] == "end") {
                if (f.size() != 1)
                    return fail("\"end\" takes no field");
                inPath = false;
                continue;
            }
            if (f[0] != "v")
                return fail("expected \"v\" or \"end\" inside a path");
            if (f.size() < 4)
                return fail("\"v\" needs x, y and bulge");
            Vertex v;
            if (!cclParseNumber(f[1], v.p.x) || !cclParseNumber(f[2], v.p.y)
                || !cclParseNumber(f[3], v.bulge))
                return fail("unreadable number in \"v\"");
            std::size_t i = 4;
            while (i < f.size()) {
                if (f[i] == "tag" && i + 3 < f.size()) {
                    long a = 0, b = 0, c = 0;
                    if (!parseLong(f[i + 1], a) || !parseLong(f[i + 2], b)
                        || !parseLong(f[i + 3], c))
                        return fail("unreadable tag");
                    v.tag.path = static_cast<std::int32_t>(a);
                    v.tag.seg = static_cast<std::int32_t>(b);
                    v.tag.user = static_cast<std::int32_t>(c);
                    i += 4;
                } else if (f[i] == "kind" && i + 1 < f.size()) {
                    if (!parseKind(f[i + 1], v.tag.kind))
                        return fail("unknown kind \"" + f[i + 1] + "\"");
                    i += 2;
                } else if (f[i] == "flags" && i + 1 < f.size()) {
                    long a = 0;
                    if (!parseLong(f[i + 1], a) || a < 0 || a > 255)
                        return fail("unreadable flags");
                    v.tag.flags = static_cast<std::uint8_t>(a);
                    i += 2;
                } else {
                    return fail("unexpected \"" + f[i] + "\" in \"v\"");
                }
            }
            out.paths.back().path.v.push_back(v);
            continue;
        }
        if (f[0] == "op") {
            if (haveOp)
                return fail("a second \"op\"");
            if (f.size() < 2)
                return fail("\"op\" needs a name");
            out.op = f[1];
            if (!pairsFrom(f, 2, out.args))
                return fail("\"op\" arguments are key and value pairs");
            haveOp = true;
        } else if (f[0] == "path") {
            if (f.size() != 2 && f.size() != 4)
                return fail("expected \"path closed|open [operand n]\"");
            CclPath p;
            if (f[1] == "closed")
                p.path.closed = true;
            else if (f[1] != "open")
                return fail("expected \"closed\" or \"open\"");
            if (f.size() == 4) {
                long n = 0;
                if (f[2] != "operand" || !parseLong(f[3], n) || n < 0 || n > 255)
                    return fail("expected \"operand n\"");
                p.operand = static_cast<int>(n);
            }
            out.paths.push_back(p);
            inPath = true;
        } else if (f[0] == "expect") {
            if (out.hasExpect)
                return fail("a second \"expect\"");
            if (!pairsFrom(f, 1, out.expect))
                return fail("\"expect\" fields are key and value pairs");
            out.hasExpect = true;
        } else {
            return fail("unknown record \"" + f[0] + "\"");
        }
    }
    ++lineNo;
    if (!header)
        return fail("expected \"camclip-case 1\"");
    if (inPath)
        return fail("a path without \"end\"");
    if (!haveOp)
        return fail("no \"op\" record");
    return true;
}

bool readCclFile(const std::string& fileName, CclCase& out, std::string* error)
{
    std::ifstream f(fileName.c_str(), std::ios::binary);
    if (!f) {
        out = CclCase();
        if (error)
            *error = "cannot open " + fileName;
        return false;
    }
    std::ostringstream ss;
    ss << f.rdbuf();
    return readCcl(ss.str(), out, error);
}

std::string writeCcl(const CclCase& c)
{
    std::string s = "camclip-case 1\n";
    for (const std::string& line : c.comments)
        s += "# " + line + "\n";
    s += "op " + c.op;
    for (const auto& kv : c.args)
        s += " " + kv.first + " " + kv.second;
    s += "\n";
    for (const CclPath& p : c.paths) {
        s += p.path.closed ? "path closed" : "path open";
        if (p.operand != 0)
            s += " operand " + std::to_string(p.operand);
        s += "\n";
        for (const Vertex& v : p.path.v) {
            s += "v " + cclNumber(v.p.x) + " " + cclNumber(v.p.y) + " " + cclNumber(v.bulge);
            s += " tag " + std::to_string(v.tag.path) + " " + std::to_string(v.tag.seg) + " "
                 + std::to_string(v.tag.user);
            if (v.tag.kind != SegKind::Source)
                s += std::string(" kind ") + cclKindName(v.tag.kind);
            if (v.tag.flags != 0)
                s += " flags " + std::to_string(static_cast<int>(v.tag.flags));
            s += "\n";
        }
        s += "end\n";
    }
    if (c.hasExpect) {
        s += "expect";
        for (const auto& kv : c.expect)
            s += " " + kv.first + " " + kv.second;
        s += "\n";
    }
    return s;
}

bool writeCclFile(const std::string& fileName, const CclCase& c, std::string* error)
{
    std::ofstream f(fileName.c_str(), std::ios::binary | std::ios::trunc);
    if (f) {
        const std::string s = writeCcl(c);
        f.write(s.data(), static_cast<std::streamsize>(s.size()));
        f.close();
    }
    if (!f) {
        if (error)
            *error = "cannot write " + fileName;
        return false;
    }
    return true;
}

std::string cclCaseDir()
{
    return std::string(sourceDir()) + "/tests/data/cases";
}

// ------------------------------------------------------------------------------- runners

void registerCclOp(const std::string& name, CclRunner runner)
{
    registry()[name] = runner;
}

CclRunner findCclOp(const std::string& name)
{
    const auto it = registry().find(name);
    return it == registry().end() ? nullptr : it->second;
}

std::vector<std::string> cclOpNames()
{
    std::vector<std::string> out;
    for (const auto& kv : registry())
        out.push_back(kv.first);
    return out;
}

bool runCcl(const CclCase& c, std::string& message)
{
    const CclRunner run = findCclOp(c.op);
    if (!run) {
        message = "no runner for op \"" + c.op + "\"";
        return false;
    }
    CclOutcome got;
    std::string error;
    if (!run(c, got, error)) {
        message = "cannot run: " + error;
        return false;
    }
    if (!c.hasExpect) {
        message = "ran; nothing expected";
        return true;
    }
    double tol = 0.0;
    if (const std::string* t = find(c.expect, "tol")) {
        // An infinite tolerance would make every number pass.
        if (!cclParseNumber(*t, tol) || !(tol >= 0.0) || !std::isfinite(tol)) {
            message = "unreadable tol \"" + *t + "\" (a finite number >= 0)";
            return false;
        }
    }
    for (const auto& kv : c.expect) {
        if (kv.first == "tol")
            continue;
        if (kv.first == "status") {
            if (got.status != kv.second) {
                message = "status " + (got.status.empty() ? std::string("(none)") : got.status)
                          + ", expected " + kv.second;
                return false;
            }
            continue;
        }
        double want = 0.0;
        if (!cclParseNumber(kv.second, want)) {
            message = "unreadable expected " + kv.first + " \"" + kv.second + "\"";
            return false;
        }
        const auto it = got.value.find(kv.first);
        if (it == got.value.end()) {
            message = "the runner does not report \"" + kv.first + "\"";
            return false;
        }
        if (got.counts.count(kv.first) != 0) {
            // A count is a whole number and is met exactly: tol is for measures.
            if (!(want == std::floor(want)) || !std::isfinite(want)) {
                message = kv.first + " is a count; expected \"" + kv.second + "\" is not a whole number";
                return false;
            }
            if (!(it->second == want)) {
                message = kv.first + " " + cclNumber(it->second) + ", expected " + kv.second
                          + " exactly (a count)";
                return false;
            }
            continue;
        }
        if (!(std::fabs(it->second - want) <= tol)) {
            message = kv.first + " " + cclNumber(it->second) + ", expected " + kv.second
                      + " within " + cclNumber(tol);
            return false;
        }
    }
    message = "as expected";
    return true;
}

} // namespace test
} // namespace camclip
