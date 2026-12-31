# Fifteen inputs for cubic T-state distillation

[Proof](proof/cubict-independent/proof.md) · [Replay guide](proof/cubict-independent/README.md) · [Exclusion certificate](proof/cubict-independent/exclusion.md) · [QArena archive](https://qarena.ai/proofs/cubict/t-cubic-p1000/cubict-independent-dsouvage-20261230.zip)

The Bravyi–Kitaev construction reaches the target with 15 noisy inputs. The lower bound reduces the verifier’s circuit model to a finite search and checks 47,750,070 blocks to exclude every smaller candidate.

| QArena instance | Proved optimum | Construction | Verified (UTC) |
|---|---|---|---|
| [t-cubic-p1000](https://qarena.ai/b/cubict/leaderboard?i=t-cubic-p1000) | 15 noisy T states | [Bravyi and Kitaev #4](https://qarena.ai/b/cubict/s/4) | 2026-12-30 |

Gao, Yuan and Yao proved the underlying theorem. This package gives the reduction for QArena and an independent computational certificate.

## Verification

The written argument combines computation with supporting Lean 4.36.0 results. The replay guide describes what each check establishes and which mathematical steps the reader must review.

The [proof directory](proof/) preserves all 22 files as QArena published them, including any original wording about pending review. [QArena](https://qarena.ai/u/dsouvage) lists the result under Proved Optimum.

Run `python verify_files.py` to check the file hashes. To compare against an independent download, run `python verify_files.py cubict-independent-dsouvage-20261230.zip` with the archive in this directory. These commands check file integrity. Follow the replay guide for the mathematical checks.

## Attribution

Dylan Souvage ([@dsouvage](https://github.com/dsouvage)) prepared this proof with AI assistance. The archived materials identify the prior work, contributions and checks. The [license notes](LICENSE.md) cover reuse and third-party material.
