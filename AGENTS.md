# Project workflow

## bbserv execution and monitoring — user preference, 2026-10-26

Launch authorized campaigns directly on bbserv using the established SSH access.
Monitor each submitted run through a terminal scheduler state, then collect the
bounded review and analyze the result. Do not default to asking the user to copy,
launch, poll or collect. If the active turn must end while a job is running,
establish a supported monitoring follow-up and clearly report its scope; never
imply background monitoring that is not active. Preserve agreed run counts,
time/data caps, checkpoint protections and no-automatic-retry rules. A failure
requires review before another solver run. Prefer verification of existing
captures when they contain the evidence needed.

## Prefer bbserv for validation — user guidance, 2026-11-29

Prefer bbserv for builds, replays and solver validation whenever feasible.
Its toolchain and execution environment are the production reference. Check
available cluster options before starting a slow local validation. Respect
explicit submission holds and avoid using resources assigned to another run.

## Chat handoffs — user guidance, 2026-11-29

Monitor response latency and repeated work as a chat grows. Recommend a fresh
handoff when either begins to slow progress. Record the current decision,
verified results, active processes and their owner, remaining action, and
submission limits so the next chat can resume without restarting work.

## Corrective reruns — user authorization, 2026-10-28

After reviewing a failure in an already agreed task, repair harness or
implementation errors and rerun the necessary validation without requesting
additional permission. This supersedes earlier no-automatic-retry language
for corrective work needed to complete that task. Preserve prior failures,
agreed cases, per-attempt time/data caps and checkpoint protections; do not
silently change scientific acceptance or add a new experiment.

## Minimum necessary evidence — user guidance, 2026-11-05

Always enforce the minimum work required to provide the evidence needed for the
user's stated decision. Choose the smallest defensible experiment, run count,
validation scope and review effort for that goal, with the required precision
and assumptions stated explicitly. Reuse qualified existing evidence. Every
additional run, control, check or review must close an identified evidence gap;
avoid redundant validation, speculative measurements and already-known findings.
Account for total turnaround time, including monitoring and review overhead.
Set the stopping point before inspecting comparative results, and report any
remaining uncertainty plainly rather than automatically extending the work.

## Regular timestep performance — user guidance, 2026-11-13

Prioritize regular timestep runtime, strong scaling and run-to-run variability
when evaluating block architecture and legacy performance. Report restart and
first-step costs separately when relevant. Restarts occur roughly every
1,000 timesteps, so restart costs should have correspondingly little weight in
performance decisions.

## Choosing performance investigations — user guidance, 2026-11-25

Start from the decision at the target workload and task count. Name the
portable change or operating choice, the smallest whole-cycle effect that
would matter, and what each possible result would change. Use saved evidence
first. Account for the final communication drain, concurrent waits and the rank
that would set the endpoint after a change. Label fixed-trace savings as a
sensitivity estimate and identify any proposed effect on other ranks.

Park a lead when its plausible benefit is marginal or its possible outcomes
lead to the same action. If its importance is still unknown, pursue the smallest
observation that could distinguish two actionable outcomes. Record the evidence
that would reopen a parked branch. Use a smaller or differently placed job
only when its result can change the decision at the target configuration.

Before freezing a timing comparison, apply its proposed scoring and stopping
rules to comparable saved controls where available. Check within-launch drift,
between-launch variation and the precision needed for the decision. For small
effects, consider matched, counterbalanced launch pairs with identical
placement, preparation and endpoints. Replicate only to resolve a specified
uncertainty within a fixed budget. Keep all regular windows in chronological
order. Treat launches within an allocation as paired observations and use
independent allocations for claims about repeatability across allocations.
Distinguish stability of the paired gain from stability of absolute runtime.
State separately what warrants the next launch and what establishes a repair
or scaling result. Set those gates before collecting candidate timings. A
redesign starts a new prospective comparison.

## Review investigation history before proceeding — user guidance, 2026-11-26

Before proposing or advancing a performance investigation, review the prior
campaigns in detail. Follow the operator and its data dependencies through
earlier names, implementations, archived worktrees, chat handoffs, source,
matched controls and saved traces. Identify what was already tested, including
changes bundled with other operations, which gates passed or failed, and which
results transfer to the current workload, placement and endpoint. Record the
remaining evidence gap and the decision it can change. Reuse existing evidence
when it resolves the question, and keep parked or failed branches closed unless
new evidence meets their reopening conditions.


## Purpose of the blocks architecture — user guidance, 2026-11-26

The blocks project exists to break the legacy limit of 160 MPI tasks for 160
Domains and achieve useful performance beyond that limit. Treat a faster
measured block160 time as the reference to beat. Use legacy160 on `main` for
the practical legacy comparison and block160 for block strong-scaling
efficiency. When closing an unsuccessful investigation, state its scope and
keep the project-level decision distinct from that investigation's verdict.

## Whole-timestep strong-scaling goal — user guidance, 2026-11-27

The goal is at least 80% strong-scaling efficiency for the complete regular
timestep at fixed global work. At each target MPI task count `p`, measure each
step through the final communication drain on all ranks. Take the maximum
elapsed time across ranks for each step before averaging the regular steps.
With `T160` from the matched, unchanged block160 reference, the acceptance
criterion is `(T160 / Tp) / (p / 160) >= 0.80`.

Use individual rank, subgroup and operator timings to diagnose changes in that
whole-step wall time. A faster subset can leave a different rank setting the
endpoint. Evaluate each target task count separately and keep intermediate
repair milestones subordinate to the 80% goal.

## Establish 160-task parity before higher-rank scaling — user guidance, 2026-11-29

First bring adaptive block160 complete regular timestep performance into line with matched legacy160. Then pursue whole-timestep strong scaling beyond the 160-Domain limit at fixed global work. Use matched block160 for efficiency and legacy160 on main as the practical reference. Park further diagnosis of small legacy/block differences while the architecture and its scaling are unresolved. Preserve numerical witnesses for rechecking after architecture changes. For performance diagnosis require comparable executed work, mesh, cadence and full communication drain. Record known numerical differences separately; revisit agreement after scaling is resolved, or sooner if a difference changes the workload or invalidates the measurement.

## Practical timing comparisons — user guidance, 2026-11-29

Prefer a mean over several consecutive warmed timesteps at matched global work and remap cadence. For each step take the maximum elapsed time across ranks through the final communication drain, then average those maxima. Reuse existing windows and report observed variation briefly. When the plausible range gives the same operating or architecture decision, proceed with that decision. Investigate drift or add matched launches only when the uncertainty can change the decision. A single launch can support a practical comparison; claims about repeatability across allocations still require independent allocations.
