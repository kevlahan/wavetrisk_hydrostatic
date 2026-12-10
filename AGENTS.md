# WaveTRISK optimized legacy performance

Start with [the optimized legacy handoff](docs/optimized-legacy-handoff.md). Work on `codex/optimized-legacy` in this checkout. The objective is to reduce elapsed whole-timestep time in the native Domain solver. Keep the paused blocks project separate and protect the production main branch, checkout and inputs.

Use the qualified 160-rank adaptive J5–J7 climate case as the starting benchmark. Review previous evidence before proposing a repair. Trace the largest credible cost on the final completing rank, including communication and remaps. Preserve numerical order, signed and pole writes, thresholds, work and physical configuration. Qualify numerics outside the timed path. Report steps 21–30 and 31–40 separately against a fresh, matched optimized legacy control. Record changes, candidate and control IDs, environment, binding, verification and results in the handoff. Launch new bbserv performance campaigns only on instruction.
