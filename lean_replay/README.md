# Replaying OpenAI's Lean proof of the Riemann hypothesis here

On 2026-12-25 this machine compiled and checked the Lean 4 proof of RH, GRH and ERH released in
[openai/math](https://github.com/openai/math) (family 384, manuscript *The extended Riemann hypothesis for Dedekind zeta
functions*, 11 December 2026). The proof is theirs; this directory is only the means to check it independently.

## What was checked

| Check | Result |
|---|---|
| Release commit | `25d68c071b4859f800ddbe07a3d51f37830104d2` |
| Toolchain | Lean `v4.34.1`, the version the proof pins |
| Mathlib | commit `d13f23b7`, the commit their manifest pins, from Mathlib's prebuilt cache |
| Modules | 1082 modules of `OAI`, the full import closure of `OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures`; they import only Lean and Mathlib |
| Static scan of the 1082 files, about 200,000 lines | no `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by`, `extern`, `unsafe`, `ofReduceBool`, `run_cmd`, `initialize`, `#eval`, `IO.Process`, `IO.FS`, `addDecl`, `csimp` or `skipKernelTC` |
| Build | all 1082 compiled, 0 errors; 17 min 37 s wall, 59 CPU-minutes on 4 cores. Lean's kernel checks every declaration as it is added |
| Statement | `Check.lean` compiles `theorem our_check_RH : RiemannHypothesis := OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis`, so their theorem has exactly the type of Mathlib's own `RiemannHypothesis`: ∀ s, riemannZeta s = 0 → (¬∃ n, s = −2(n+1)) → s ≠ 1 → s.re = 1/2 |
| Axioms | RH, GRH and ERH each depend only on `propext`, `Classical.choice`, `Quot.sound` |
| Kernel replay from scratch | `leanchecker --fresh` on the RH module re-added every declaration of the module and of everything it imports, Mathlib included, through Lean's kernel: exit status 0 in 34 min 24 s (`results/kernel_fresh.txt`) |

The outputs are in `results/` (`build_summary.txt`, `check_output.txt`, `kernel_fresh.txt`). The same checks, at a larger scale and with six independent kernels, were reported by
M. Rubinstein on 12 December 2026 (https://mrubinst.github.io/openai-erh-lean-check/).

## What this does and does not establish

It establishes that Lean, with Mathlib's definitions and the three standard axioms, accepts a proof of Mathlib's
statement of RH. It relies on Lean's kernel and on Mathlib's definition of `riemannZeta`. It does not explain the proof:
the human-readable argument is the 145-page manuscript, which has not completed peer review.

## Reproducing

```sh
bash lean_replay/replay.sh <work_dir>            # about 20 minutes on 4 cores, about 8 GB of disk
bash lean_replay/replay.sh <work_dir> --kernel   # adds a from-scratch kernel replay of everything imported
```

The script installs the pinned toolchain, fetches only the needed files of the pinned commit (shallow, blobless,
sparse), recomputes the import closure with `closure.py` and compares it with `closure_modules.txt`, builds a minimal
project (`lakefile.toml`: Mathlib pinned, their modules only, not their 60-package lakefile), and runs `Check.lean`.
