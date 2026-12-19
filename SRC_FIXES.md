# OpenSees source fixes for parallel verification (Windows MPI build)

Found by `tests/windows_parallel/verify.py` running `tests/windows_parallel/models.tcl`.
The fixes are not specific to Windows; the bugs affect every OpenSeesMP/OpenSeesSP build.

## 1. OpenSeesMP: `eigen` crashes at 2+ ranks (ArpackSOE never told it is parallel)

**Symptom:** `WARNING MumpsParallelSOE::setB() - incompatible sizes 30 and 27`, then rank 1
exits with `c0000374` (heap corruption). 1 rank works.

**Root cause:** `ArpackSOE` has a parallel code path, keyed on `processID != -1`. It covers:
- the global size taken as the max equation number over all ranks in `setSize`;
- merging M*v over ranks in `ArpackSolver::myMv`;
- `checkSameInt` on the ARPACK `ido` flag;
- P0 setting B while the other ranks zero it.

Only `sendSelf`/`recvSelf` set `processID` and the channels, and only OpenSeesSP uses those.
In OpenSeesMP the `eigen` command builds `new ArpackSOE(shift)` and never gives it the rank
or channels. Each rank then:
- sizes M and the ARPACK vectors from its local graph (27);
- runs ARPACK alone;
- hands a 27-long B to a `MumpsParallelSOE` sized for the global 30 equations.

Before commit **36586f2d5** (fmk, 2013-11-07, "fixing Arpack SOE options"), the `eigen`
command built its own `MumpsParallelSOE` for Arpack and called `setProcessID(OPS_rank)` and
`setChannels(numChannels, theChannels)` on it. That commit made Arpack reuse the analysis
LinearSOE and dropped the calls. Nothing replaced them on the `ArpackSOE` itself.

**Fix:**
- `SRC/system_of_eqn/eigenSOE/ArpackSOE.{h,cpp}`: add `setProcessID(int)` and
  `setChannels(int, Channel **)`, the same as in `MumpsParallelSOE`.
- `SRC/tcl/commands.cpp` (`eigen`, `_PARALLEL_INTERPRETERS` only): after creating an
  `ArpackSOE`, call them with `OPS_rank` and `numChannels`/`theChannels`. Only do this when
  the analysis LinearSOE is a parallel one (`MumpsParallelSOE` or
  `DistributedProfileSPDLinSOE`). OpenSeesMP runs with a serial system, where each rank
  solves its own model, keep the old behaviour.

**Rest of the parallel path, checked for MP:**
- `setSize` uses the same max-vertex-tag exchange as `MumpsParallelSOE::setSize`, so
  `Msize` matches the linear system's size.
- Each rank assembles M only from its own elements and nodes. `myMv` then sums the local
  M*v over ranks, and both the diagonal and the element-by-element path give that local
  part. The models put nodal mass on one owning rank only, which MP needs anyway, as it
  does for loads.
- Every rank runs ARPACK on the same full-length vectors. The start vector is deterministic,
  so the `ido` sequences match, and `checkSameInt` checks that they do.
- `solve`: P0 sets B and the other ranks zero theirs. `MumpsParallelSOE::solve` and
  `DistributedProfileSPDLinSOE::solve` both sum B on P0 and send X to every rank.
- Every rank holds the full eigenvectors. Each DOF_Group picks out its own equations.

## 2. OpenSeesSP: `reactions` is 0 at nodes whose elements were moved into subdomains

**Symptom:** `frame.static.baseM` = 0 instead of 1080 at 2 and 4 subdomains.
`cant.static.baseM` is correct in the same runs.

**Root cause:** there are three defects.
- `PartitionedDomain::calculateNodalReactions` and `ShadowSubdomain::calculateNodalReactions`
  take a `bool`. The virtual `Domain::calculateNodalReactions(int flag)` takes an int
  (0 = static, 1 = with inertia, 2 = rayleigh), so neither overrides it. Recorders that call
  it through a `Domain*` reach `Domain::calculateNodalReactions` on P0 only. The Tcl command
  goes through the bool overload, which turns flag 2 into `true`.
- Commit **95574db2e** (fmk, 2012-03-03, "bug fix PART 1 -- reaction recorder") commented
  out the loop that tells each subdomain to compute its reactions. That commit also made
  `Domain::calculateNodalReactions` skip subdomain elements. No "PART 2" commit was ever made.
- `ActorSubdomain` tested `msgData(0) == 0` to pick the inertia flag. `msgData(0)` holds the
  message tag (98), so the flag was never read. `ShadowSubdomain` also sent the bool
  inverted.

**Why the cantilever was right and the frame was 0:** OpenSeesSP keeps partition 1 on P0
(`OPS_USING_MAIN_DOMAIN`, `mpiMain.cpp`). The partitioner moves a node that belongs to only
one other partition out of P0 into that subdomain. `nodeReaction` then reads it there via
`PartitionedDomain::getNodeResponse` and `ShadowSubdomain::getNodeResponse`. With the loop
commented out, nothing ever computed reactions in a subdomain, so such a node returns its
initial zero reaction. The cantilever's base element stayed in partition 1 on P0, so P0's own
`Domain::calculateNodalReactions` handled it. The frame's base column went to another
partition. At sp-1 everything is in partition 1, which is why sp-1 passed.

A third case was also broken, with no symptom in these models. A boundary node, shared by
several partitions, stays on P0, and each subdomain holds a copy of it. P0's reaction there
summed only the P0 elements. The subdomains' element forces were never added in.

**Fix:**
- `PartitionedDomain`/`ShadowSubdomain`: `calculateNodalReactions(int flag)`, which now
  overrides the `Domain` virtual and carries 0/1/2 unchanged.
- `ActorSubdomain`: call `calculateNodalReactions(msgData(1))`.
- `PartitionedDomain::calculateNodalReactions` brings the subdomain loop back.
- Each subdomain's reaction at its external nodes is added to P0's copy of the node by
  `PartitionedDomain::addSubdomainBoundaryReactions()`, which the Tcl `reactions` command
  calls. This first went into `calculateNodalReactions` itself; that broke reaction
  recorders, see section 3.

  This does not double count. `Subdomain::addExternalNode` makes the copy with
  `Node(*node, false)`, so it has no mass and no Rayleigh term. The partitioner keeps nodal
  loads on external nodes in P0. So the copy's reaction is exactly that subdomain's element
  forces. P0's own node already holds the nodal term (load, inertia, damping) and the forces
  of the P0 elements.

**Why the loop might have been commented out:** the commit message gives no reason. The loop
alone could not double count: a subdomain's nodes, internal or copies, are separate `Node`
objects in another process, and nothing came back to P0. The same commit stopped `Domain`
from calling `Element::addResistingForceToNodalReaction` on Subdomain "elements". That
default adds the condensed subdomain resisting force onto P0's boundary nodes, which would
double count once subdomain reactions are also gathered. A plausible reading is that PART 1
removed both paths and the gathering step meant for PART 2 was never written. This patch is
that gathering step.

**Note:** `Subdomain::addResistingForceToNodalReaction(bool)` also does not override
`Element::addResistingForceToNodalReaction(int)`. It is harmless now because `Domain` skips
subdomains, so it is left alone.

## 3. OpenSeesSP: a `reaction` Node recorder aborts with "Message truncated" (from fix 2)

**Symptom:** with a `recorder Node ... reaction`, OpenSeesSP at 2+ ranks aborts right after
partitioning: `Fatal error in internal_Recv: Message truncated ... MPI_Recv(... count=4,
MPI_INT, 1, ...)`. The `reactions` command works. Found on a 114k-node building model; the
first version of fix 2 introduced it.

**Root cause:** in `Domain::commit` P0 commits its elements before it runs its recorders, and
its elements include the subdomains. So each subdomain commits, and runs its own copy of the
recorder, first. That copy's `DataFileStream::write` sends its rows to P0 at once, unasked
(`sendVector`, received later by P0's `DataFileStream::write`). P0's recorder then calls
`calculateNodalReactions`. The first version of fix 2 sent `getNodeResponse` there and
waited for a 4-int reply, but the first message waiting from the subdomain was the recorder
rows.

**Fix:** split the request/reply part out of `calculateNodalReactions`.
- `PartitionedDomain::calculateNodalReactions` sends the subdomains only one-way messages
  (compute your reactions), so it is safe from a recorder.
- New `PartitionedDomain::addSubdomainBoundaryReactions()` holds the boundary-node loop
  (request/reply). The Tcl `reactions` command calls it under `_PARALLEL_PROCESSING`. A
  script command runs when the subdomains wait in their message loop with nothing pending.

`reactions` + `nodeReaction` give the same values as fix 2. Reaction recorders work as they
did before fix 2: each subdomain's copy records its own nodes and sends the rows to P0.

## 4. OpenSeesSP: SurfaceLoad loads are split differently in subdomains

**Symptom:** OpenSeesSP displacements and reactions differ from serial by ~1e-4 relative
at 2+ ranks (1 rank matches) while the total load agrees. Only with SurfaceLoad elements on
non-rectangular quads.

**Root cause:** `SurfaceLoad::GsPts` (Gauss points) is a static array. It was zero at
definition and filled in only by the full constructor. A subdomain's SurfaceLoads are made
with the default constructor and `recvSelf`, and no SurfaceLoad is ever built with the full
constructor in that process, so all four Gauss points stay at (0,0). Each node then gets 1/4
of the panel load instead of the consistent share. For a flat quad the total is unchanged;
for a rectangle the split is the same too, which hid the bug.

**Fix:** `SRC/element/surfaceLoad/SurfaceLoad.cpp` sets the Gauss points where the static
array is defined and no longer in the constructor.

## 5. OpenSeesMP: `eigen` still crashes when an existing ArpackSOE is reused (from fix 1)

Found by an AI code review of fix 1, then reproduced with `tests/windows_parallel/eigen_reuse.tcl`.

**Symptom:** an MP script runs a first `eigen` with a serial system, then switches to
`system Mumps` and calls `eigen` again. At 2 ranks the second eigen aborts with heap
corruption (`c0000374`), the same symptom as fix 1.

**Root cause:** there are two defects.
- Fix 1 set the rank and channels only where `eigen` creates a new ArpackSOE. A later `eigen`
  with the same solver type, or an `analysis` that reuses `theEigenSOE`, keeps the existing
  ArpackSOE, which still has `processID = -1`.
- `ArpackSolver::solve` reallocates the ARPACK work arrays (`v`, `workd`, `resid`,
  `eigenvectors`, ...) only when the number of modes grows, not when the problem size `n`
  changes. After an eigen on a smaller problem, ARPACK writes past them. With only the first
  defect fixed, the script above aborts with an access violation (`c0000005`). This is not
  specific to MP: in a serial run, `eigen N`, then more nodes, then `eigen N` again does the
  same.

**Fix:**
- `SRC/tcl/commands.cpp`: `setArpackParallelInfo()` gives an ArpackSOE the rank and channels
  when the current LinearSOE is `MumpsParallelSOE` or `DistributedProfileSPDLinSOE`, and
  clears them otherwise. It runs on every `eigen` and when `analysis` reuses an eigen SOE.
  Only `_PARALLEL_INTERPRETERS` builds do anything.
- `SRC/system_of_eqn/eigenSOE/ArpackSolver.{h,cpp}`: reallocate the work arrays when `n`
  changes too (`sizeAlloc`).

**Test:** `eigen_reuse.tcl` at 2 ranks gives 87.0 and 6478.12 on both ranks (3 runs out of
3). The build before fix 5 aborts in 3 runs out of 3. It is a separate script and not part
of `models.tcl`. A version of it that is valid at 4 ranks runs into the numberer problem
described under "Not fixed" below.

## Files changed

- `SRC/system_of_eqn/eigenSOE/ArpackSOE.h`, `ArpackSOE.cpp`
- `SRC/system_of_eqn/eigenSOE/ArpackSolver.h`, `ArpackSolver.cpp`
- `SRC/tcl/commands.cpp`
- `SRC/domain/domain/partitioned/PartitionedDomain.h`, `PartitionedDomain.cpp`
- `SRC/domain/subdomain/ShadowSubdomain.h`, `ShadowSubdomain.cpp`
- `SRC/domain/subdomain/ActorSubdomain.cpp`
- `SRC/element/surfaceLoad/SurfaceLoad.cpp`

## Related test-model change (not in SRC/)

`tests/windows_parallel/models.tcl`, A3, now uses `integrator ParallelDisplacementControl` in
MP mode. Once the eigen fix let MP get past A2, plain `DisplacementControl` failed with "Node
does not exist" on ranks that do not hold the tip node. Their scripts stopped while rank 0
waited in `analyze`, so mp-2 hung.

`models.tcl` model C adds regressions for fixes 3 and 4, both checked in all modes:
- C1, the A1 cantilever with its base moment read through a `reaction` Node recorder
  (closed form 10 L). Nodes along the whole length are recorded: recording node 1 alone did
  not trigger the bug.
- C2, a 4 x 4 plate of skewed ShellDKGQ quads under SurfaceLoad pressure, centre deflection
  checked against serial.

Against the build before fixes 3 and 4, sp-2 and sp-4 failed C1 (abort, "Message
truncated"). In an earlier run where C1 recorded node 1 only (no abort), C2 differed from serial by 1.3e-3 (sp-2) and 5.6e-4 (sp-4).

## Result

After fixes 3 and 4 (2026-12-18 18:49 build): all 7 runs PASS, C1 = 1000 and C2 within
6e-16 of serial in every mode. The 114k-node skyline tower (ShellDKGQ/DKGT, 91k SurfaceLoads,
73 rigid diaphragms) matches serial at sp-2 and sp-4: displacements 1.3e-15, recorder
reactions 3.8e-15, `reactions` command 4.3e-15 (relative to the largest value).

Earlier result, before fixes 3 and 4:

`build-mpi\verify\verification.md` (2026-12-18 16:37): all 7 runs (serial, sp-1/2/4,
mp-1/2/4) PASS, and the overall result is PASS. There are no warnings in the sp/mp logs, and
no processes are left running after the runs.

## Not fixed: OpenSeesMP eigen after switching from numberer Plain to ParallelPlain

Found while testing fix 5. In MP, the A2 cantilever with `numberer Plain`, `system Mumps`,
`analysis Static`, then `numberer ParallelPlain` and `eigen 2` gives 534.8 and 15869 instead
of 87 and 6478 at 4 ranks, with no warning. 2 ranks are correct, and so is a script that
gives `numberer ParallelPlain` before the first `analysis`. A new `analysis Static` after
the switch does not help. The build before fix 5 gives the same values. Not investigated
further.

## Not fixed: OpenSeesSP cannot change `system` after partitioning

A second `system` command once the model is partitioned fails on the subdomains with
`StaticDomainDecompositionAnalysis::recvSelf - failed to get the Solver`, followed by an MPI
"Message truncated" abort or a hang. The same happens with the build before fix 5.

## Not fixed: the OpenSeesPy path

`SRC/interpreter/OpenSeesCommands.cpp` (OpenSeesPy and parallel Python) creates
`ArpackSOE(shift)` the same way. It needs the same `setProcessID`/`setChannels` calls under
`_PARALLEL_INTERPRETERS`. That path is not built or tested here.
