# Security policy

CamClip takes geometry that may come from untrusted files (DXF, G-code, user drawings). A crash,
a hang, unbounded memory use, undefined behaviour, or a result that breaks a stated guarantee on
some input are all fair reports.

## Supported versions

| Version | Supported |
|---|---|
| 1.1.x | Yes |
| 1.0.0-rc1 and earlier | No |

Fixes go into the latest release.

## Reporting a vulnerability

Please report security problems privately through GitHub's private vulnerability reporting:
open the repository's **Security** tab and choose **Report a vulnerability**. Do not open a
public issue for them.

Include the smallest input that shows the problem (a `.ccl` captured case or a coordinate list,
see [CONTRIBUTING.md](CONTRIBUTING.md)), the operation and options, the CamClip version
(`camclip::versionString()`), and your platform and compiler. You will get an answer as soon as
possible; a confirmed problem is fixed and released, and you are credited unless you ask not to
be.

Ordinary geometry bugs with no security impact can go in a public issue with the "Geometry bug"
form.
