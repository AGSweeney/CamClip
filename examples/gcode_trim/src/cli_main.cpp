// G-code Trim: console entry point (same as gcode_trim --cli). SPDX-License-Identifier: MIT

#include <cstdio>
#include <string>
#include <vector>

#include "cli.h"

int main(int argc, char** argv)
{
    std::vector<std::string> args(argv + 1, argv + argc);
    gt::CmdLine c;
    std::string err;
    if (!gt::parseCmdLine(args, c, &err)) {
        std::fprintf(stderr, "gcode_trim: %s\n%s", err.c_str(), gt::usageText());
        return 1;
    }
    if (c.help) {
        std::printf("%s", gt::usageText());
        return 0;
    }
    return gt::runCli(c);
}
