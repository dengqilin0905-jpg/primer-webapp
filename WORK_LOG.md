# Software release work log

The software release is built from the public main baseline using an allowlisted, sanitized source snapshot. Private development history is not imported. Laboratory worktrees and datasets are preserved separately.

Resources are explicit external configuration: presets/maps, project registrations, identities, annotations, original provider workbooks and optional workflow rules. Public defaults are empty registries and generic workbooks; examples and tests are artificial. A private regression suite preserves the existing scientific assertions outside Git.

Publication checks inspect both the current software tree and new reachable Git objects. CI never deploys. Installation, public synthetic tests, private scientific regression, real-case comparisons and protected-source hashes are verified before delivery. Detailed private evidence stays outside this repository.

The v0.4.1 distribution adds an offline Windows x64 ZIP and fixes verification-ledger file handles on Windows. Build from the tagged software snapshot, use the locked dependencies, and verify the exact packaged ZIP on Windows plus a clean wheel install on Linux before publishing. The historical private integration evidence applies to the v0.4.0 source baseline.
