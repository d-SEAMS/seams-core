# Security Policy

The d-SEAMS maintainers take security vulnerabilities seriously across the C++20 engine (`seams-core`), the `libseams` C ABI, trajectory parsers, and all language bindings.

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities.

Instead, report vulnerabilities privately through GitHub Security Advisories at https://github.com/d-SEAMS/seams-core/security/advisories/new (preferred) or by email to `rgoswami@ieee.org`.

Include the affected repository, version or tag (`vX.Y.Z`), or commit hash, a minimal input file or reproduction steps (such as a malformed trajectory frame or C API call sequence), and the observed impact (memory safety violation, out-of-bounds read/write, denial of service) along with any suggested mitigation.

## Response Targets

| Stage or severity | Target |
| --- | --- |
| Acknowledgment | Within 2 business days |
| Initial triage and severity assessment | Within 5 business days |
| Critical or High vulnerabilities | Patched, documented in `CHANGELOG.md`, and released as a top priority |
| Medium or Low vulnerabilities | Scheduled into the next maintenance release |

## Supported Versions

Security fixes are released on the latest `vX.Y.Z` tag on `main`. Please upgrade to the latest release before reporting issues already addressed in `CHANGELOG.md`.

## Safe Harbor

Good-faith security research and responsible disclosure will not face legal action from the d-SEAMS maintainers.
