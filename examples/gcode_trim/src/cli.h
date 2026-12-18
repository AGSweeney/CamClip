// G-code Trim: the command line. SPDX-License-Identifier: MIT
#pragma once

#include "options.h"

namespace gt {

// Trims, writes the output, prints the stats; with --verify checks the result.
// 0 success, 1 error, 2 verification failed.
int runCli(const CmdLine& c);

} // namespace gt
