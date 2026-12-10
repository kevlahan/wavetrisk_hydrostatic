# Optimized legacy performance

See the [completed cleanup and restart record](blocks-cleanup-result.md) for the measured bbserv allocation, archived branches and restore locations.

This checkout starts from `c45e7115287c5103e83e68298edd0c3aff7f0034`, the independent job 56949 reconstruction of the optimized 160-rank control. The development objective is to reduce elapsed time to advance the native Domain solver. The first reference problem is adaptive J5–J7 at 160 MPI ranks, one physical core and thread per rank, Simple Physics, 30 layers, area-integrated L2 tolerance 0.05 and fixed dt 103.56320214342861 s. Normal remaps occur at steps 5, 10, 15, 20, 25, 30, 35 and 40.

## Control and qualification

The three qualified settings are `WT_BOUNDARY_CACHE=cached`, `WT_FLUX_969=candidate` and `WT_VELOCITY_SWEEP=single`. Keep floating-point contraction disabled. The packager substitutes the qualification driver for the climate driver in its output archive. The checked-out production driver is separate. See [the source audit](control-and-j7-audit.md), [packager](../test/climate/control160/package.py) and [56949 receipt](../test/climate/control160/56949.json).

The sealed source hash is `8a828baf439cf230b22d6f73e8a7b80780a2a3df298f5c4238081089c4a7e3ea`. Compare the complete trajectory of 160 Domains at 41 states, all flux work, the threshold stream and terminal compressed checkpoint. Check actual rank placement and linked libraries. The fixed initial checkpoint hashes to `8c7b651c2d6bc6f481838163591565771e1f9a95fd54ec9adf0ce9b74a117e2d`. The threshold and endpoint hashes are `018bf58e7e4ab3699e22dbd368347b5e8079b6c6e31d9eff41095d2bcd5b61f6` and `9d29cb9c115301cf41a3a5b8b1c0ba2c04a3bcfb372117748eec61957637153a`.

The bbserv reference lives in `/home/kevlahan/wavetrisk-legacy-reference`. Its `sealed` directory holds the original qualification kit. Its `inputs` directory holds local copies of the helpers, fixtures, library fingerprints, placement and oracle the relocated verifier uses. To run it in a new private directory after authorization, copy `qualify.py`, `run.sbatch` and the sealed source tarball there, and link the verified `inputs` directory alongside them. Submit `sbatch run.sbatch` from that new directory. Keep the compiler, placement, build and qualification receipts in the job's attempt directory. Stage candidate sources privately through the packager and check them against their intended modifications.

Jobs 56901 and 56902 measured 299.903/317.932 ms and 308.758/322.411 ms in steps 21–30/31–40, respectively. The equal-weight pooled mean is 312.251 ms. For a performance claim, use a fresh matched control on the same allocation, rank maxima through the final communication, both late windows, remap/ordinary results, and trial variability. The rebuild check is a numerical acceptance test. Its timing is placement dependent.

## Starting a new investigation

Use the controls already obtained for redundant flux publication, cached generic boundaries, the single parent tendency sweep, single-allocation growth and unused send-list removal. The latter two are separate experiments, outside the qualified starting commit. Profile the native solver before selecting a new repair and price any opportunity against the current whole-step baseline. The former blocks project's 160→320 target applied to a different architecture. [Prior results and failed experiments](blocks-project-closeout.md) · [Verified compact evidence including the sealed legacy source](blocks-closeout-evidence.zip)

Local historical Git bundle, exact dirty worktree snapshots and restore records live under `/Users/kevlahan/wavetrisk-codex-archive-20261210`. The bbserv campaign inventory, release ledger and recovery checks live under `/home/kevlahan/wavetrisk-recovery-20261210`. Use the recovery ledger before relying on any pre-cleanup path in historical handoffs.

## Recovery qualification on 10 December 2026

The packager in this checkout reproduced the contents of all 202 sealed 56949 source members. The checked-in verifier looks for its reference data in an adjacent `inputs` directory and matches the relocated driver used for the rebuild. Job 57312 rebuilt the code, checked the Simple Physics objects and linked libraries, then matched the 160-Domain work trajectory, thresholds and checkpoint across all eight remaps. Mean full steps were 273.342 and 302.526 ms in the two late windows. This was a single restore run. The [machine-readable recovery receipt](cleanup-qualification.json) also records the successful blocks and replay checks for the paused project.

## Loose RK historical records

The bbserv recovery README at `/home/kevlahan/wavetrisk-recovery-20261210/README.md` indexes the retained kits, campaign manifest and restoration tools. Its `loose-rk/` subdirectory contains `home-rk.tar.gz` with all 120 former top-level RK records, including eight inactive lock files. They are optional for restarting blocks or optimizing legacy. The archive uses the original basenames. Its README gives restore instructions, `SHA256SUMS` lists every member, and `receipt.json` records successful test extraction and removal of the home copies. Archive SHA-256 is `64a5f33094b786328ff7832743d0568e17d417a82944e852ba12695ce436fe5c`.

## bbserv home consolidation on 10 December 2026

The active benchmark remains in `/home/kevlahan/wavetrisk-legacy-reference`. The recovery root is `/home/kevlahan/wavetrisk-recovery-20261210`. Its `campaigns/legacy/`, `campaigns/blocks/` and `campaigns/unclassified/` directories hold the 44, 13 and 13 former home-directory campaigns respectively, each under its original basename. Five loose block tarballs and two original checksum sidecars are in `loose-blocks/`, with a new SHA256SUMS for all seven. The 120 earlier loose RK records remain in `loose-rk/home-rk.tar.gz`.

For archived citations, translate old absolute paths through `organization/moves.json`. Use original home-relative names with `restore-campaign.py`. The symlink and historical script audit is in `organization/dependency-audit.json`. All 33 adjusted symlinks resolve. Historical scripts can still contain old absolute paths. The recovery guide at `organization/README.md` describes private reruns, retained driver backups and rollback. Consolidation reduced the visible top-level real directory count from 80 to 10 through same-filesystem renames.

The post-move native rebuild (57324) matched all 6,560 Domain states across eight remaps, the threshold stream and the compressed checkpoint. Adaptive blocks (57325) matched their qualified endpoints at 160 and 320 ranks. Dense blocks (57326) matched at 160 and 320 ranks and on the 320-rank probe. All nine replay outputs (57327) reproduced their original checksums. All four jobs completed with exit code zero. See the [post-move qualification receipt](home-relocation-qualification.json) and its bbserv original, `organization/verified.json`. These checks qualify restartability. Performance work still requires fresh matched controls.

## Historical bbserv tools and qualification kits

The recovery tree's `history/` directory holds the former home entries `bbserv-campaign-history-through-321/`, `bbserv-cleanup-20261102-165308/`, `wavetrisk-kits/`, `cleanup-bbserv.py`, `cleanup-native-20261102.py`, `clone-v4.py` and `clone-v5.py`. Each kept its basename. For this move use `organization/history-moves.json` under `/home/kevlahan/wavetrisk-recovery-20261210`. It records the seven old and new paths, filesystem identities, four script hashes and four repaired day-500 grid links. Older scripts can contain historical absolute paths. The active native qualification starts in `/home/kevlahan/wavetrisk-legacy-reference`. Seven visible real directories remain at home after this consolidation.
