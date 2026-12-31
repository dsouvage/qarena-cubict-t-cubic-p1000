# QArena cubic T projection, 15 inputs

[Proof and verifier correspondence](proof.md) for the ranked [t-cubic-p1000 instance](https://qarena.ai/b/cubict/leaderboard?i=t-cubic-p1000). The [lower-bound certificate](exclusion.md) and [15-input attainment check](check.py) prove the optimum under the signed-Pauli verifier. This is a computer-assisted proof. Its mathematical source is [Gao, Yuan and Yao, Theorem 3](https://arxiv.org/pdf/2612.10263v1#page=4) and [Supplemental Section XIV](https://arxiv.org/pdf/2612.10263v1#page=37). The constructive endpoint is [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025). The package includes fresh source code and all intermediate tables. No external table, evidence archive or network connection is needed.

## Rebuild and replay

Use a 64-bit Linux environment with Python 3.10+ and a C++20 compiler supporting unsigned 128-bit integers, such as recent GCC or Clang. Run from this directory, keeping assertions enabled.

```sh
python3 -I -B replay.py
```

The default compiler command is `c++`. Set `CXX` to select another local compiler. All compiled programs are temporary. The complete single-process replay took a few minutes on the test machine. It checks all 32,768 fault masks of the upper-bound construction and compares freshly computed lower-bound tables byte for byte with their stored counterparts. It also checks the 72,338,773,089,450 labelled support count, runs the phase screen two ways, verifies every projected affine image and exercises the search on 44 positive controls. The final computation excludes all 47,750,070 inner quadratics over 306 surviving sign families.

If a separate build is desired, compile `census/{supports,orbits,screen,phases}.cpp` as the four same-named executables with `-O3 -std=c++20`. Compile `census/screen.cpp` once more with `-DDIRECT_FACES` as `screen-direct`. Run `python3 -I -B replay.py --bin /path/to/executables` with those five binaries.

## Additional independent arithmetic

```sh
python3 -I -B check.py
lean -j 1 Cubic.lean
```

The first command is already part of the full replay. It computes both logical amplitudes and both marked-state tests on all masks and verifies the polynomials, including 35 harmful triples, clean acceptance 1/1024 and the diagnostic fractions. The optional Lean 4.36.0 file checks the first three vanishing conditions, pair and triple syndrome identities, and low-order and diagnostic arithmetic. The physical reduction and exhaustive census are outside the Lean formalization. The lower bound relies on the written deductions and the correctness of the included integer programs, compiler and execution environment.

## Official replay

From the root of the [QArena cubict verifier bundle](https://qarena.ai/b/cubict/verifier), version `182051991151`, use

```sh
python -I -B verifiers/run_one.py cubict t-cubic-p1000 example/t-cubic-p1000.json
```

The example in the bundle and the local copy are byte-identical. The result is accepted with score 15 inputs. The only ranking field is `inputs`.

| File | SHA-256 |
|---|---|
| verifiers/cubict.py | `308cf799559cf94bd7d3c50d039bd36410e3f19ea2a8b79c5b4beeac3d35f1c1` |
| instances/cubict/t-cubic-p1000.json | `6bf2c5c2e1a92a1f260b2da7d92bc815ab7a22b761612ccc68c449af201f010d` |
| t-cubic-p1000.json | `78999301de36e35c2019f1b4d94e41da771a35a7abcd7976a5eb993713b35afc` |

## Attribution

The bundled example, LICENSE and NOTICE are unmodified copies from the QArena verifier distribution, copyright 2026 The QArena authors, Apache License 2.0. The new verifier correspondence, independent implementations and Lean arithmetic by @dsouvage are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The cited research retains its authorship. OpenAI Codex assisted with the work.
