# Security Policy

## Supported Versions

| Version | Supported |
|---|---|
| 2.1.x (Cyrius) | ✅ |
| 2.0.x (Cyrius) | ✅ its fixes ship in 2.1, which changes no public function |
| 1.4.x and earlier (Rust, frozen in `rust-old/`) | ❌ no fixes, no releases: its successor is 2.x |

## Reporting a Vulnerability

If you discover a security vulnerability in ushma, please report it
responsibly through **GitHub Security Advisories**:

1. Go to the [Security tab](../../security/advisories) of this repository.
2. Click **"Report a vulnerability"**.
3. Fill in the details and submit.

**Do not open a public issue for security vulnerabilities.**

## Response Timeline

| Action | Target |
|---|---|
| Acknowledgement | Within **48 hours** |
| Initial assessment | Within **5 business days** |
| Fix for critical severity | Within **14 days** |
| Fix for high severity | Within **30 days** |
| Fix for moderate/low severity | Next scheduled release |

## Scope

This policy covers the `ushma` library and its published bundles (`dist/ushma.cyr`, `dist/ushma-ai.cyr`), including
the daimon client's network handling in `[lib.ai]` (the request it builds, the key it carries, the answers it
reads). Vulnerabilities
in dependencies should be reported to the respective upstream projects (and
flagged here if they affect ushma users).

## Disclosure

We follow coordinated disclosure. Once a fix is released, we will publish a
security advisory crediting the reporter (unless anonymity is requested).
