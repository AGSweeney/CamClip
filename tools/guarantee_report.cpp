// CamClip v1. SPDX-License-Identifier: MIT
//
// guarantee_report: the guarantee report of a test run. Reads the
// log ctest writes for a run (Testing/Temporary/LastTest.log in the build directory) and writes,
// as Markdown, every GUARANTEE line the tests printed (the bound, the measured worst
// case, the fraction of the bound used, the number of cases), grouped by test, with a summary of
// the run. t_check is left out: it tests the harness itself with planted violations.
//
// Usage: guarantee_report <LastTest.log> <output.md> [build description]
//
// To refresh docs/guarantees.md after a run of the default suite in build:
//
//   ctest --test-dir build -j4 -E "t_noding_long_f8|bench_offset"
//   build/bin/guarantee_report build/Testing/Temporary/LastTest.log docs/guarantees.md "Release, MinGW g++ 13"
//
// Returns 1 if the log cannot be read, if it holds no guarantee, or if a guarantee is VIOLATED (the
// report is written all the same).
//
// The number of lines depends on the optional data of the build. The differential tests (d_*)
// are built only with Clipper2 (CAMCLIP_FETCH_CLIPPER2 or CAMCLIP_CLIPPER2_DIR), and the lines
// and timings of the sample drawings (bird1, bird2, Breakme; CAMCLIP_SAMPLE_DIR, not distributed)
// are skipped without them. A clean clone therefore reports fewer lines than a run with both.

#include <cstdio>
#include <ctime>
#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace {

struct Line {
    std::string id, op, bound, worst, used, cases;
};

std::string trim(const std::string& s)
{
    const std::size_t a = s.find_first_not_of(" \t\r");
    if (a == std::string::npos)
        return std::string();
    const std::size_t b = s.find_last_not_of(" \t\r");
    return s.substr(a, b - a + 1);
}

// The date of the run as YYYY-MM-DD, from ctest's "Start testing: <Mon> <day> <hh:mm> <zone>" line,
// which gives the computer's local date without a year: the year is the current one, or the one
// before for a run in a later month than today. The time and the zone are left out. Empty if the
// line does not parse.
std::string runDate(const std::string& start)
{
    static const char* const months[12] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                           "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    if (start.size() < 5)
        return std::string();
    int month = 0;
    while (month < 12 && start.compare(0, 3, months[month]) != 0)
        ++month;
    if (month == 12)
        return std::string();
    int day = 0;
    std::size_t i = start.find_first_not_of(' ', 3);
    while (i != std::string::npos && i < start.size() && start[i] >= '0' && start[i] <= '9' && day < 100)
        day = day * 10 + (start[i++] - '0');
    if (day < 1 || day > 31)
        return std::string();
    const std::time_t now = std::time(nullptr);
    const std::tm* utc = std::gmtime(&now);
    if (!utc)
        return std::string();
    int year = utc->tm_year + 1900;
    if (month > utc->tm_mon)
        --year;
    if (year < 1000 || year > 9999)
        return std::string();
    char text[32];
    std::snprintf(text, sizeof text, "%04d-%02d-%02d", year, month + 1, day);
    return text;
}

// "GUARANTEE <id> bound <= <b>, worst <w>, <used>, <n> cases"
bool parse(const std::string& text, Line& g)
{
    const std::string head = "GUARANTEE ";
    if (text.compare(0, head.size(), head) != 0)
        return false;
    const std::size_t b = text.rfind(" bound ");
    const std::size_t w = text.find(", worst ", b == std::string::npos ? 0 : b);
    const std::size_t c = text.rfind(", ");
    if (b == std::string::npos || w == std::string::npos || c == std::string::npos || c <= w)
        return false;
    g.id = trim(text.substr(head.size(), b - head.size()));
    const std::string bound = trim(text.substr(b + 7, w - b - 7));   // "<= 4"
    g.op = bound.substr(0, 2);
    g.bound = trim(bound.substr(2));
    const std::string rest = text.substr(w + 8, c - w - 8);          // "<w>, <used>"
    const std::size_t k = rest.find(", ");
    if (k == std::string::npos)
        return false;
    g.worst = trim(rest.substr(0, k));
    g.used = trim(rest.substr(k + 2));
    g.cases = trim(text.substr(c + 2));
    const std::size_t sp = g.cases.find(' ');
    if (sp != std::string::npos)
        g.cases = g.cases.substr(0, sp);
    return true;
}

std::string escape(const std::string& s)
{
    std::string out;
    for (char ch : s) {
        if (ch == '|')
            out += "\\|";
        else
            out += ch;
    }
    return out;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 3) {
        std::printf("usage: %s <LastTest.log> <output.md> [build description]\n", argv[0]);
        return 2;
    }
    std::ifstream in(argv[1]);
    if (!in) {
        std::printf("guarantee_report: cannot read %s\n", argv[1]);
        return 1;
    }
    const std::string build = argc > 3 ? argv[3] : "";
    std::vector<std::string> order;
    std::map<std::string, std::vector<Line>> byTest;
    std::map<std::string, std::string> summary;   // the "N checks, M failures" line of each test
    std::string test, line, startTime;
    while (std::getline(in, line)) {
        line = trim(line);
        if (startTime.empty() && line.compare(0, 14, "Start testing:") == 0)
            startTime = trim(line.substr(14));
        const std::size_t t = line.find(" Test: ");
        if (t != std::string::npos && line.find('/') < t && line.find_first_not_of("0123456789/") == t) {
            test = trim(line.substr(t + 7));
            continue;
        }
        if (test.empty() || test == "t_check")
            continue;
        Line g;
        if (parse(line, g)) {
            if (!byTest.count(test))
                order.push_back(test);
            byTest[test].push_back(g);
        } else if (line.find(" checks, ") != std::string::npos && line.find(" failures") != std::string::npos) {
            summary[test] = line;
        }
    }
    long total = 0, violated = 0;
    for (const auto& kv : byTest)
        for (const Line& g : kv.second) {
            ++total;
            violated += g.used.find("VIOLATED") != std::string::npos;
        }
    std::ofstream out(argv[2], std::ios::binary);
    if (!out) {
        std::printf("guarantee_report: cannot write %s\n", argv[2]);
        return 1;
    }
    out << "# CamClip: the guarantee report\n\n";
    out << "Generated by `tools/guarantee_report.cpp` from the log of one run of the default test suite";
    const std::string date = runDate(startTime);
    if (!date.empty())
        out << " (" << date << ")";
    if (!build.empty())
        out << ", " << build;
    out << ". Do not edit by hand: run the suite and the tool again (see the head of the tool).\n\n";
    out << "Every line is one numbered check: a guarantee of the manual (G1 to G16), a property (P1 to P27), "
           "a gate of the noding method, or a check of a module, with its bound, the measured worst case "
           "over every case the test ran, the fraction of the bound that case used (\"exact\": a bound of 0 met "
           "exactly; \"margin\": a bound of 0 met with that margin), and the number of cases. The ids are those "
           "of the tests' headers; the long tests (label long) are not part of this run. The comparisons with "
           "Clipper2 (tests d_*) and the lines of the sample drawings (bird1, bird2, Breakme; not distributed "
           "with CamClip) are present only when the build has that optional data.\n\n";
    out << "**" << total << " guarantee lines from " << order.size() << " tests, " << violated << " violated.**\n\n";
    for (const std::string& name : order) {
        out << "## " << name << "\n\n";
        if (summary.count(name))
            out << "`" << summary[name] << "`\n\n";
        out << "| Check | Bound | Worst measured | Used | Cases |\n|---|---|---|---|---|\n";
        for (const Line& g : byTest[name])
            out << "| " << escape(g.id) << " | " << escape(g.op) << " " << escape(g.bound) << " | " << escape(g.worst)
                << " | " << escape(g.used) << " | " << escape(g.cases) << " |\n";
        out << "\n";
    }
    std::printf("guarantee_report: %ld guarantee lines from %zu tests, %ld violated, written to %s\n", total, order.size(),
                violated, argv[2]);
    return total == 0 || violated > 0 ? 1 : 0;
}
