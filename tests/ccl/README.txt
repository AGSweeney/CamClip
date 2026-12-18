Runners for captured cases (tests/support/ccl.h).

One file per module that owns operations, named op_<module>.cpp. Every .cpp in this directory
is compiled into tools/ccl_run; nothing else has to be edited. A file registers its runners
with a static object:

    #include "ccl.h"
    #include "camclip/offset.h"

    namespace {
    using namespace camclip;
    using namespace camclip::test;

    bool runOffset(const CclCase& c, CclOutcome& out, std::string& error)
    {
        if (!c.has("delta")) {
            error = "delta is missing";
            return false;
        }
        ...
        out.setStatus(result.status());
        out.setCount("loops", static_cast<long>(result.size()));
        out.value["area"] = result.area();
        return true;
    }

    const CclOpRegistrar kOffset("offset", runOffset);
    } // namespace

The expect record of a case is compared with what the runner reports: "status" as text, a
count (reported with setCount: loops, paths, pieces, ...) exactly, every other key as a number
within "tol", which must be finite. Report every count with setCount: a count written straight
into out.value would be compared within the tolerance of the case. A case whose op has no
runner fails.
