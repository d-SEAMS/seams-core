# Security Policy

The d-SEAMS maintainers take security vulnerabilities seriously across the C++20 engine (`seams-core`), the `libseams` C ABI, trajectory parsers, and all language bindings.

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities.

Instead, report vulnerabilities privately through either:

- **GitHub Security Advisories (preferred):** https://github.com/d-SEAMS/seams-core/security/advisories/new
- **Email:** `rgoswami@ieee.org`

Include as much of the following as you can:
- Affected repository, version/tag (`vX.Y.Z`), or commit SHA
- Minimal input file or reproduction steps (e.g., malformed trajectory frame or C API call sequence)
- Observed impact (memory safety violation, out-of-bounds read/write, denial of service) and any suggested mitigation

## Response Targets

- **Acknowledgment:** within **2 business days**
- **Initial triage and severity assessment:** within **5 business days**
- **Critical / High vulnerabilities:** patched, documented in `CHANGELOG.md`, and released as a top priority
- **Medium / Low vulnerabilities:** scheduled into the next maintenance release

## Supported Versions

Security fixes are released on the latest `vX.Y.Z` tag on `main`. Please upgrade to the latest release before reporting issues already addressed in `CHANGELOG.md`.

## Safe Harbor

Good-faith security research and responsible disclosure will not face legal action from the d-SEAMS maintainers.
