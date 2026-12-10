# Blocks cleanup and optimized legacy restart

The blocks scaling project is paused. The active project is `/Users/kevlahan/wavetrisk-optimized-legacy` on `codex/optimized-legacy`. Its solver sources match the qualified control at `c45e7115287c5103e83e68298edd0c3aff7f0034`. The packager reproduced all 202 source members of the sealed job 56949 kit. [Legacy project handoff](optimized-legacy-handoff.md) · [Scientific closeout and failed experiments](blocks-project-closeout.md)

## Recovery tests

| bbserv jobs | Recovery result |
|---|---|
| 57312 | Rebuilt the native optimized legacy solver against the recorded libraries and physics objects. Matched 6,560 adaptive Domain states, flux work, thresholds, eight remaps and the final compressed checkpoint. |
| 57313 and 57314 | Rebuilt the adaptive blocks solver and checked both 160 and 320 ranks against the legacy trajectory and per-Domain endpoint streams. Both aggregates matched `70bd7c5f972421ac5545904b41038f4dc6fa826a8ad1dda8cdf286005021598e`. |
| 57315 and 57316 | Rebuilt the dense blocks solver. The 160-rank control, 320-rank control, and 320-rank ready-patch schedule matched the dense native work, masks, thresholds and final checkpoint. All three endpoint aggregates matched `ea7942d0d309684299c757cf50c3241aa38a29e9e84ebcc30fe9dbb889250867`. |
| 57317 | Rebuilt the offline analysis against private copies of the dense trace inputs. All nine decision outputs, including both sensitivity windows, matched their archived checksums. |

The [numerical and scheduler receipt](cleanup-qualification.json) identifies the binaries and output hashes. The bbserv native project at `/home/kevlahan/wavetrisk-legacy-reference` contains the sealed source, self-contained verifier, complete fixture and acceptance record. The original 56949 control and both 56901/56902 timing controls remain in their protected directories. The separate blocks builds and replay live under `/home/kevlahan/wavetrisk-recovery-20261210`.

## Local Git history

Seven historical Codex branch refs and six worktrees were retired. Eight historical dirty worktrees were independently restored and verified, including the two retained inside the main checkout. Checks covered regular contents, symlinks, modes, untracked and ignored files, index state and staged and unstaged changes. The main branch stayed at `5ca6de1d8fd08612c8046f27ae687a4b627eb9ef`. The historical `codex/block-architecture-restart` and `codex/archive/stage325-locality-qualification` branches remain attached to those nested directories. Both remote repositories and all tags retain their original refs.

The local archive at `/Users/kevlahan/wavetrisk-codex-archive-20261210` contains a README, branch and worktree maps, snapshots, independent restore checkouts, all refs and original common Git metadata. It also retains 167 still-available source kits and evidence files from named local scratch directories. Historical scratch paths already absent are recorded in the scratch manifest. The complete historical Git bundle SHA-256 is `e19156994bc6644c4bdb8869b7e492fcee40db06d258622710bf8ebf21e01f5e`, verified on the Mac and on bbserv. Running the restored solver uses data on bbserv and requires no external drive.

## bbserv retention

The review covered 340 named campaign roots. Fifty-seven legacy-related or uncertain roots were protected in full. The file-level manifest covers 1,599,757 entries in the other 283 roots. Each retained regular file has a SHA-256 and a path back to its packed content. The release list identifies each intentionally discarded diagnostic trace, generated recipe or visualization. Original production locations and jobs were excluded.

Job 57321 byte-compared 320 historical wider-halo files against their twins, reproduced both original per-layout aggregate hashes, then released 95,634,236,416 allocated bytes (89.07 GiB). Generated restore-test scratch accounted for another 2.26 GiB of transient allocation. The final net measurement charges the space occupied by the evidence archive and the new legacy reference. It counts hard-linked blocks once.

The recovery README and `restore-campaign.py` are in `/home/kevlahan/wavetrisk-recovery-20261210`. Supply an unused output directory and the original campaign root or relative subtree to restore. The database `inventory.sqlite` maps old paths to contents, metadata or a discard reason. The archive can reproduce retained historical files exactly. Discarded raw MPI arrival streams cannot be re-created from a fresh run.

## Measured result

The cleanup released **587.21 GiB net** of the bbserv project allocation, or 90.57%. The 648.36 GiB starting inventory fell to 29.27 GiB at its original locations. The two new recovery and legacy directories added 31.88 GiB after accounting for hard links. Total retained storage was 61.15 GiB. Of 340 original campaign roots, 270 were removed and 70 remain. The 57 protected roots were retained in full.

Job 57320 archived 1,501,221 retained regular-file paths using 995,276 unique content hashes and read back every packed object. Job 57323 regrouped related files and verified the reconstructed bytes. It avoided 47.12 GiB of redundant archive storage. The archive includes all 37 unique large `test_checkpoint_*.bin.zst` contents measured in the reviewed set. Copies of immutable fixture and profile files created for the restore test share data blocks at 6,452 paths, saving another 4.58 GiB. Their paths still resolve independently after an unlink, and the archive contains a separate verified copy. Use private copies for any write.

The earlier 613 GiB estimate allowed 5 GiB beyond the selected live assets. You elected to keep the full verified historical archive on bbserv. It includes additional sources, unique checkpoints, original visualizations and numerical records from retired experiments. The final audit matched all surviving paths against the manifest and matched all 57 protected directory allocations in the original hard-link counting order. The separately counted legacy timing directory shares 610,448,896 bytes with its preserved phase-control neighbor. The final archive occupies 30.54 GiB, with a verified manifest and restoration tool on bbserv. No external device is needed. The project allocation is measured with one deduplicated set of `du` inputs. The new focused branch and tested verifier are also preserved in `/home/kevlahan/wavetrisk-legacy-reference/optimized-legacy-start.bundle`, which builds on the historical bundle. The shared filesystem's total free space also reflects other jobs and users.

Original numerical checks, the nine replay outputs, restore extraction and terminal job states are recorded in the [recovery qualification](cleanup-qualification.json) and [cleanup receipt](cleanup-result.json). The full exact-file release and retention ledgers remain in the bbserv recovery directory.


## Final retirement of the two nested historical worktrees

On 10 December 2026 the two branches retained in the initial cleanup were retired after fresh checksum comparisons of both live worktrees with their complete snapshots. The commit IDs, staged and unstaged binary patches, index entries and Git status matched the independent restore checkouts. The main checkout's branch, commit, status and diffs matched their pre-retirement values. The active repository now has two local branches, `main` and `codex/optimized-legacy`.

| Former branch | Archived tip | Directory in the local development archive |
|---|---|---|
| `codex/archive/stage325-locality-qualification` | `dab0bfb6b` | `archive--stage325-locality-qualification/` |
| `codex/block-architecture-restart` | `73e8eed21` | `block-architecture-restart/` |

The archive is at `/Users/kevlahan/wavetrisk-codex-archive-20261210`. Use the named directory's `restore-check/` to inspect the saved working state. Follow the archive README to reconstruct a fresh working copy. The final path and commit receipt is `final-two-retirement.json`.
