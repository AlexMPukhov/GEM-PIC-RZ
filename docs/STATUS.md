# GEM-PIC-RZ: state of the work

Development history and open items, for Claude sessions and developers. The rules are in `CLAUDE.md`; the user
documentation is `README.md`. Moved here from `CLAUDE.md` on 2026-12-10, text unchanged below "History".

## Open work

- `beam_field = auto` (mean-field beam push also with a plasma lens; ctest wiggle_beam): branch `beam-field-auto`,
  not merged.
- Multi-GPU, step 5e: device-resident beam list (bookkeeping on the device) and CUDA-aware MPI; waiting for the
  round-2 profiles from JUPITER (Thomas Wilson).
- `numerics.beam_consistent` in the MPI pipeline (needs c1b at half-cell b and the flux across block edges).
- Metal wall: varying radius together with `theta_stiff`.
- Chained runs: import of protons / ions from openPMD files (ask Alexander first); a matched lattice for the FEL
  stage of the example.
- openPMD: reconstructed t = const output (option, not done); Anton Golovanov's deck and LASY file are awaited.
- Density files: QUARZ and VLPL should read the same format (not done there).
- Physics: density down-ramp injection vs FBPIC (attributed to the GT2 choice; GT1 is future work): discuss with
  Alexander before working on it.

## History

- **FEL** (separate paper): draft, notes and handoff are in the PRIVATE repository AlexMPukhov/CLAUDE-notes
  (`gem-pic-rz/`); read them there if that repository is in the session. Benchmarks here:
  `benchmarks/harmonics/` (emission test, FEL deck), `benchmarks/genesis_seeded/`; the FEL result data are private too.
- Code paper: arXiv:2610.31622 (v1 source in `paper/arxiv_v1/`); journal version for J. Comput. Phys. in
  `paper/gempic_rz.tex` (elsarticle, highlights, Elsevier end statements). Code DOI 10.5281/zenodo.23600178.
- GPU check: `benchmarks/gpu/` (gpu_check.sh, check_1gpu.sh; first real-GPU results on an RTX 5090 in the README there).
- **Flying focus** (luminal Bessel pulse fed through the radial boundary, `flying_focus` block): handover in
  `docs/flying_focus_handoff.md`; tests and production decks in `benchmarks/flying_focus/` (README there).
- **LASY** laser files (merged, PR #1): `laser.file` (import, exact propagation, `inject = boundary`) and
  `output.lasy` (export), `src/laser_file.*`, ctest `lasy`, docs/input_deck.md. Motivation: flying focus /
  structured light prepared in LASY. ctest lasy passes on a real GPU (RTX 5090); MPI checked in tests/mpi.sh (3 ranks = serial).
- **Multi-GPU plan** (MPI pipeline + GPU engine), branch `distfields`:
  1. done: distributed storage in the MPI pipeline: `Fields`/`Currents` store only [n0, n0 + ns) with
     global-index accessors; every rank keeps its block and 2 pf + 6 ghost slices (`pipelineBlock()` in
     pipeline.cpp, `StorageBlock` in simulation.hpp).
  2. done: every rank BUILDS only its block (lasers, LASY lasers, flying focus, bunch self-fields: for v < c the
     zeta solve is a Thomas sweep across the ranks, bit-identical to one rank); restart reads the block from the
     checkpoint (hyperslabs); the initial output goes through the pipeline. Results bit-identical to
     `GEMPIC_FULL_STORAGE=1`; tests/mpi.sh passes with range checks.
  3. done: block-wise output (Simulation::beginOutput / outputBlock / endOutput with one sink per format, HDF5
     hyperslabs); the pipeline streams the blocks of the ranks through rank 0 (at most two blocks there). Files
     of 3 ranks = serial files (h5diff: only date / input_deck differ).
  4. done (branch `mpi-mean-field`): mean-field beam push (`beam_field = mean`) in MPI: `PipelineRun::meanPhase`
     does the second push of step k at the start of step k+1 (F^1 below the block from the R message, the front
     rank's results in the F message); tags in Particle::id pair the two pushes across ranks; F^1 of the absorber
     layer is used before the absorber, as serially. tests/mpi.sh: 1 rank pipelined = serial (exact), 2-4 ranks
     and a 3 -> 2 restart = serial; planar undulator at lambda_u/16 on 3 ranks: eps_nx 0.0067 um as serial.
     Merged (PR #2). dE/E in bunches.txt is now accumulated centred (Moments::gmean, gM2; branch
     centred-energy-spread): the old sum gamma^2 - (sum gamma)^2 / Q was 27 % low at dE/E = 4e-6, gamma = 1000,
     and differed between rank counts; ctest energy_spread checks it against the particle data.
  5. done (PRs #4-#6, merged 2026-10-24/25): the GPU engine on the block of an MPI rank, backend = cuda (or
     GEMPIC_PIPELINE_ENGINE=1 with backend = openmp, the GPU emulation build, for testing); one GPU per rank
     from the node-local rank. 5a device arrays in the host layout with slice offsets (FieldsV n0/ns, CurrV
     k0/nk; whole window bit-identical). 5b the zeta march of a block (Engine::marchBlock, Engine::march shared
     with step(), absorbSlices per final slice with pre-absorber values; PipelineRun::deviceMarch). 5c the beam
     push of the own list, the continued pushes and the halo copies (Engine::pushBeams; host bookkeeping on the
     returned states), deposits into c1b / H and the filter across the block edges (deviceBeamCurrent with
     Engine::combine/filter/zero/addCurrents, AUX_H / AUX_RW). 5d the mean phase (pushBeams with wMean = 0.5
     after uploading F^1 with the pre-absorber values; deviceBeamCurrent(C0B, ..., meanPhase = true)).
     Emulation = serial on all tests/mpi.sh decks; CUDA build compiles (nvcc 13.4, sm_90). Open, 5e: transfers
     per step are still whole blocks (fold, c0b, c0s up; fnew, c1b, c1s down; the beam list up and down) and
     the MPI messages go through the host (CUDA-aware MPI later) - decide after the first JUPITER timings.
  6. real-GPU tests and the scaling series (1, 4, 16, 64 GPUs) on JUPITER / JUWELS Booster, run by Thomas
     Wilson: scripts in benchmarks/jupiter/ (README there: build.sh, check.sbatch = GPU vs serial on 1-4 GPUs,
     submit_scaling.sh + scaling.sbatch + cpu_reference.sbatch, collect.sh = table). Dry-run in WSL with
     stand-ins for srun/sbatch/nvidia-smi and the emulation binary. Results 2026-10-26 in
     benchmarks/jupiter/README.md (35/35 ctests, 1-4 GPUs = serial; 4/16/64 GPUs: LWFA 88/66/28 %, FEL 64/47/30 %
     efficiency; 1 GH200 node = 2.6x (LWFA) / 1.4x (FEL) one CPU node). The engine part scales ideally (engine
     profile = 1/P); all losses are host side. Critical cycle: steady step = whole step + the prefix before the R
     message (messages, mean phase, diagnostics, beam push, uploads), so the prefix counts twice.
     5e round 1 (branch `device-resident`, 2026-10-26): level s^0 + currents stay on the device (recvRear uploads
     only ghosts; Engine::swapPreAbsorber for the mean phase), per-step diagnostics on a host thread during the
     next step (PipelineRun::dueDiag/joinDiag/finishDiag; output/checkpoint steps synchronous), sparse FEL slice
     tables to rank 0, `pipeline profile` + time per step after the fill (GEMPIC_PROFILE=1), weak-scaling scripts
     (submit_weak.sh). Emulation: files and console bit-identical to main. Waiting for Tom's round-2 profiles.
     Open: device-resident beam list (bookkeeping on the device), CUDA-aware MPI.
     6a done (2026-10-25, branch gpu-rtx5090): first real-GPU run, one RTX 5090 (cc 12.0, CUDA 13.0, no MPI, so
     1 rank): ctest of the GPU build 29/30 pass + gui skipped (python 3.6); benchmarks/gpu/check_1gpu.sh (the
     1-rank part of check.sbatch, no Slurm) 0 failed comparisons, GPU = serial to all printed digits (engine and
     pipelined block march, FEL mean-field push, flying focus), planar eps_nx 0.0067 um. Fixed: axis_refine /
     bunch_functions ran backend = openmp, rejected by a CUDA build (now the parallel backend of the build).
     Timings vs 20 threads: lwfa_heavy 6.4x faster, FEL 0.9x (FP64-bound field solve: GeForce FP64 = 1/64,
     not representative of GH200); FEL pipelined +27 s over the engine outside the engine phases (5e transfers).
     Still open: several GPUs (MPI) and representative timings on JUPITER.
- **Thin, intense, low-gamma beams** (branch `beam-self-field-2`; README "Thin, intense beams"; ctest thin_ring):
  `numerics.beam_consistent` ((1/4,1/2,1/4) beam sources in the half-cell equations, charge-conserving radial
  flux in the R update, all modes) and `numerics.theta_stiff` (theta per radial eigenmode of E_z, B_z:
  pentadiagonal implicit matrices, FieldSolver::St; engine: leader-sequential solves in solveSliceTeam). Off by
  default (bit-identical when off). Open: beam_consistent in the MPI pipeline (needs c1b at half-cell b and the
  flux across block edges); team-parallel theta_stiff solves on the GPU: done (2026-12-18, see below). Private context: CLAUDE-notes
  gem-pic-rz/self_field/HANDOVER.md.
- **theta_stiff on the GPU** (branch `gpu-stiff-partition`, 2026-12-18; docs/gpu.md section 7, ctest
  stiff_partition_*): a chained LWFA stage (laser and bunches from files, Nr 245, Nzeta 2240, theta_stiff = 1) ran at 6 s/step on
  the RTX 5090 vs 2.5 s/step on 24 CPU threads; GEMPIC_PROFILE: field solve 5.5 of 6 s (the leader-sequential S and
  banded-LU solves, 2 busy threads per slice). Fix: with numerics.tridiag = partition the S solves use the partition
  method (TriV) and the pentadiagonal matrix is factored as al2 (Lap - lambda_+)(Lap - lambda_-) (TriVC, complex
  partition data; FieldSolver::Stiff al1, al2). 5.96 -> 1.15 s/step (theta_stiff = 0: 0.78 s/step); serial and CPU-thread
  paths unchanged.
- **Dielectric and source filters on the GPU** (same branch, 2026-12-18; docs/gpu.md section 7, ctest
  band_partition_*): the pentadiagonal solves of the dielectric slice matrices and of the vector filter of
  plasma.smooth_length / numerics.beam_smooth_length are cut into 2x2 complex blocks (block-tridiagonal, matrix rebuilt
  from the Banded5 factors on the host, BlkV) and solved by the block partition method on all threads; the scalar
  filter (j_z, densities) by the partition method. Found on the way: a host-only helper called in a device lambda
  (nvcc warning 20011) gave a wrong scratch pointer and no smoothing at all on the GPU; that warning is now an error.
- **Electrons that quiver across trap_gamma** (branch `trap-return-warning`, 2026-12-26; README "Electrons that quiver
  across `trap_gamma`", ctest trap_return_*). Electrons quivering in a self-steepened pulse crossed trap_gamma = 20, went to
  the beam list and back and made short-wavelength E_x. Cause (numbers in the README): the beam list deposits a point per
  level although such an electron slips many zeta cells per step, and the point at the hand-over repeats a part of the
  path the stream has deposited. Done: run-time warning (Simulation::warnRestreamed, plasma
  electrons only, all backends and MPI), docs. The
  deposit is unchanged. **Open, Alexander's decision (it changes the trapping criterion):** hand a streaming electron over
  only when its slip per step (1 - v_z) Delta / v_z is at most ~1 zeta cell. In an experiment this gave the result of
  trap_gamma = 1000 (to the printed digits), with trap_gamma = 20 and with 0. But it also delays real trapping: in tests/trap_split.deck
  (Delta = 4 um, 10 steps) no electron was handed over, instead of 261 on the list. The limit (1 cell?) needs a real
  injection case. The alternative, a deposit along the path without the repeated part, leaves 0.45 % (reference 0.13 %)
  and changes the beam current of all trapped electrons; MPI would need new halo exchange.
- **Split of heavy trapped macroparticles** (branch `trap-split`, 2026-12-18; numerics.trap_max_charge /
  trap_split_max, README "Heavy trapped macroparticles", ctest trap_split_*, trap_split_mpi). Found while chasing a
  CPU/GPU difference of a chained LWFA stage (trailing-bunch emittances far apart, two runs each):
  no engine difference (serial = 24 OpenMP threads to step 48; 12 threads, the partition solver on the CPU and the GPU
  with Thomas or partition each give their own rounding realisation, apart by whole trapped macroparticles at step
  48-99). Cause: the stretched radial grid had its fine region inside the bubble radius; the trapped sheath
  electrons from the coarse part carried 50-100 times the charge of those from near the axis (q ~ r dr), ~10 on the axis. Alexander (2026-12-18): "split
  them to an reasonable weight". A trapped macroparticle above the limit joins the beam list as n = ceil(|q|/limit)
  pieces (<= trap_split_max = 64), same momentum and zeta, radii spread over its radial cell (exact charge, momentum,
  current, centre of charge). Default auto = 2 pi (c/omega_p) dr_min Delta n0 / (ppc_r ppc_phi) (proposed by Claude;
  Alexander: "Yes, auto on", accepted on 2026-12-18). Serial (Simulation::trapToBeam), engine (trap kernel; the beam list /
  MPI trap list reserve room for the pieces, Engine::trapSplitExtra), MPI host pipeline. The same deck with
  trap_max_charge = off is bit-identical to before. Reruns of the case (CLAUDE-notes): with a fine radial region
  covering the bubble sheath the trapped charge falls about 7 times and agrees between runs to ~10 %; the emittance
  of a heavily loaded second bucket still scatters +-60 % between runs (6 runs, continuous spread, no CPU/GPU
  difference: a noise-seeded instability). The split removes point charges; it does not replace radial resolution
  at the bubble sheath.
- **Metal wall** (branch `metal-wall`; block `wall`, README "Metal walls", ctest wall_*): perfectly conducting
  wall r = r_w(z) inside the grid (FieldSolver::setWall: last face K, ghost centre of E_z at r_w, zero B_z flux,
  fields outside zero; absorber off). Sloped wall: E_z = -r_w' E_r at the wall (kept in e[K]); widening wall: the
  field continues into the opened annulus (Simulation/Engine::extendWall). Serial, engine, pipeline and MPI.
  Against the modal theory of the tube (tests/wall.py, the scheme's dispersion relation): 0.8 % straight, 1.0 %
  12 -> 9 um taper. Open: varying radius with theta_stiff; reflections (backward waves) are outside the model.
  Asked for by Alexander (waveguides of variable radius); dielectric structures were discussed, not started.
- **Dielectric media** (branch `dielectric`, 2026-11-05; block `dielectric`, README "Dielectric media", ctest
  dielectric_*): constant eps(r, z) as the polarization current J = -d_zeta(chi E), trapezoidal over the half-cells
  (running J along zeta, J^0 recomputed from the stored s^0: no extra state); coupled pentadiagonal (B_z, E_z) per
  mode built by probing (src/dielectric.cpp). Serial, engine, MPI (J in the F message, corrected L in the R
  message). Tests: DWA tube vs TM_0n / HEM_1n modal theory, Cherenkov cone, laser slippage vs the scheme's
  dispersion. Physics (Alexander): keep the GEM model; the energy flow of non-synchronous fields is that of the
  reduced system (DWA TM01 beta_g 0.40 vs Maxwell 0.33), documented. Merged (PR #28).
- **Bound electrons** (branch `bound-electrons`; block `bound_electrons`, README "Bound electrons", ctest bound_*):
  Maxwell-Bloch V-type atom (Rb D1 + D2 built in; Alexander: V-system, scalar dipole along x, ADK per level, no
  damping by default) on cell centres x n_phi angles (src/bloch.hpp node step: Cayley with pre-warped frequencies
  and coupling factor tan x/(x cos x); src/bound.*); medium current into the existing current inputs (trapezoidal
  slice current, half-cell current); `ion = <block>` links it to neutral atoms: depopulation, macro-atoms ionize
  with population-weighted ADK. Serial, engine (OpenMP / CUDA: BoundV node kernels in Engine::march, state
  uploaded before and downloaded after every march) and MPI (host or device march; state in the F message).
  Result: resonant excitation lowers the Rb ionization threshold (a0 5e-4 instead of ~1e-3).
- **Chained runs** (2026-11-05; handoff CLAUDE-notes gem-pic-rz/chain_handoff.md): `examples/chain_lwfa_fel/`
  (stage 1 down-ramp injection with FBPIC, stage1_fbpic.py; handoff.py; stage 2 acceleration and stage 3 lens,
  chicane, helical undulator with GEM-PIC-RZ; run_chain.sh [ranks]; README there with the numbers), ctest `chain`
  (tests/chain.sh: import moments vs python, chicane shift on the particle data, FEL growth) and `mpi_chain`.
  Alexander: down-ramp injection belongs to a full PIC code (GEM-PIC-RZ traps there, charge unreliable); ionization
  injection, acceleration, transport and FEL in GEM-PIC-RZ. The FEL stage of the example keeps one plasma lens on
  purpose (his choice: demo as is); a matched lattice is the next step for a quantitative case.
  MPI synchronization points (pipeline.cpp eventIn / drain / syncEvent / exchangeGhosts): `bunch.z_start` (PR #25,
  merged) and thin chicanes (branch mpi-chicane): the pipeline is drained at the event step, the beam gathered, the
  event applied as serially (self-fields solved across the ranks), ghosts from the owners, restart-like new start;
  ctest mpi_events (1-4 ranks, mean push, restarts across the event, device emulation = serial). Under Slurm run MPI
  tests with --ntasks >= 4 (a 1-task allocation binds all ranks to one core). Open: E (import of protons/ions from
  openPMD files), ask Alexander first.
- **Memory / output volume** (branch `output-volume`, 2026-11-08): Alexei Petrenko's DWA microbuncher run (16 MPI
  ranks, every = 5, particles, text + openPMD) filled a 46 GB VM at z = 1.02 m. Not a leak: the 16 ranks stay at
  4.4 GB; the output files (0.40 GB per output step, 41 GB) took the RAM. Now the first output step reports
  "output volume: ..." with a warning for tmpfs / too little free space, and the run ends with "peak memory: ...";
  ctest output_volume. README "Memory and output volume".
- **Agent skills** (branch `agent-skill`, 2026-11-18; `skills/gempic-rz-setup`, `skills/gempic-rz-simulation`,
  docs/agent_skill.md, README "Agent skill"): open Agent Skills format (SKILL.md), installed with
  `npx skills add AlexMPukhov/GEM-PIC-RZ` or by copying the folders. After editing docs/input_deck.md or one of the
  examples copied into the skill run `sh tools/sync_skills.sh`; a new deck key that the skill should know is
  written as `block.key` in the skill files. ctest `agent_skill` checks format, copies, keys and runs the decks.
  The skills are public text: nothing from CLAUDE-notes goes in. QUARZ and VLPL can follow the same pattern.
- **openPMD z = const snapshots** (branch `openpmd-zplane`, 2026-11-10; feedback of Anton Golovanov, FBPIC user):
  an output step is the plane z = s (slice zeta crossed it at t = (s - zeta)/c), not a t = const snapshot.
  Alexander's decision: extend openPMD with position snapshots, GEM-PIC-RZ writes them. Iteration attributes
  snapshotType = "position", snapshotAxis, snapshotPosition(+UnitSI), snapshotAxisVelocity; particle record `time`
  (BeamPhysics); axis label z = zeta + s and time = s/c kept for old readers. Proposal docs/openpmd_zplane.md
  (Alexander opens the openPMD pull request himself; issue #161 of openPMD-standard is related). Also:
  Bug fixed (Anton): uniform n_e, Zn_i came out multiplied by n_ref = n0/n_c in SI (too small; missing / n_ref; native records were
  right); ctest openpmd checks the SI density of a uniform plasma. input_deck moved out of the iteration (/input_deck).
  native_* records only with openpmd_grid = native/both (default now uniform), every species in every file
  (empty = zero-length), bunch.file picks the only non-empty species. ctest openpmd_viewer (openpmd-viewer 1.11
  on atto in /storage2/pukhov/opmdv/pylib). Not done (option): reconstructed t = const output by copying each
  slice at the level s = c t* + zeta (about L/dz steps of buffering). Waiting: Anton's markdown (one more
  "straightforward mistake"), his deck + LASY file for the field-energy growth with ionized He (flying focus).
- **Density profiles from files** (branch `density-file`, 2026-11-21; README "Density profiles from files", ctest
  density_file_*, part 12 of tests/mpi.sh, examples/gas_jet/): `plasma.density_file` and the same in `ion` blocks
  with profile = own (src/density_file.*, PlasmaConfig::density). Format spec for all codes: docs/density_file.md
  (Alexander: "1D, 2D and 3D for the 3D code. The header must define the geometry"): text header
  `# geometry = z | rz | xz | xyz`, columns layout or grid layout (uniform / list axes), optional
  `# transverse = "f(r, x, y)"` for geometry z; or an openPMD mesh, regular or rectilinear. GEM-PIC-RZ reads
  z and rz and rejects xz / xyz (an azimuthal average of 3D files only with his OK). Alexander's decisions: no SourceLAB-specific
  interface; the unit in the file decides (physical unit = absolute density, none = factor on `density`); text
  and openPMD; 1D and 2D; strict combinations (no z_points with a file, no radial_profile with n(r, z)); zero
  outside the file unless file_outside = hold. The profile enters only the host-side loading
  (Simulation::loadFresh, boundBegin), so engine and MPI need nothing more. The format is meant to be the
  hydro -> PIC hand-off too; QUARZ and VLPL should take the same format (not done).
- **Common input form of the VLPL family** (branch `deck-standard`, 2026-11-26; Alexander accepted the standard for
  VLPL, GEM-PIC-RZ and QUARZ on that day): the block form, units and key names of GEM-PIC-RZ are the reference, so
  here only named blocks were added: `bunch witness { }`, `laser drive { }` (Block::tag in src/deck.*, case kept,
  unique per type; override `"bunch witness.charge=20 pC"`, also by the key `name`; for bunch and ion the tag is the
  species name, BlockReader::name). ctest deck_parser. QUARZ and VLPL read the common names as aliases on their
  branches `deck-standard`; the private repository VLPL-Family has the survey and the cross-code caveats.
- Open physics issue: density down-ramp injection vs FBPIC (attributed to the GT2 choice; GT1 future work).
- **Muons, pions, heavy bunch particles** (branch `muon-species`, 2026-12-06; README "Muons, pions and other heavy
  bunch particles", ctest muon_*, a part of tests/mpi.sh, examples/muon_taper/): `bunch.species` muon-/muon+/pion-/
  pion+/antiproton (PDG masses in units.hpp), `bunch.particle.mass` + `bunch.particle.charge` (charge of one particle in e,
  any value; `bunch.charge` is the total charge) for anything else: Alexander, 2026-12-06: arbitrary
  charge-to-mass ratio in ALL codes, known lifetimes for the known particles; common key names species, mass,
  charge (here particle.charge), lifetime, decay. Radiation reaction only for |Z| = 1 (refused otherwise).
  `bunch.decay` on by default for muons and pions (accepted by Alexander on 2026-12-06; decay = off switches it
  off) and for any species with `lifetime`: weight loss q -> q exp(-dt/(gamma tau)) in the four copies of the beam push
  (decayStep in radiation.hpp, rates in RadParams; no random numbers, serial = MPI). Pions: `bunch.decay_products`
  (on by default; Alexander 2026-12-06: "add the correct pions decay with products ... we don't breed too many
  macroparticles"): pi -> mu nu by in-place conversion, one pion macroparticle becomes one muon macroparticle of
  the same weight; the remaining proper lifetime is drawn at loading (decayArm: Particle::w, angle tag in
  Particle::Zi, both free for beam particles and in the checkpoint) and counted down in decayStep, so nothing
  depends on step, backend or ranks; the muons are an extra BunchConfig `<name>_mu` appended in Config::fromDeck
  (parent / product indices; skipped in initBunches). Muons the same way (Alexander 2026-12-06: "yes, add the muon product too"):
  mu -> e nu nu, Michel spectrum, isotropic (unpolarized), daughter bunch `<name>_e` / `<name>_mu_e`
  (RadParams::prodKind); a muon born from a pion gets its clock at birth. Decay electrons below numerics.vz_min
  take the existing path of slow beam particles (status 3: one crossing of the window as a streaming particle,
  counted in n_restreamed), fraction 0.9 (1 - beta) / (1 - 0.8 beta). Default decay_products = on for the whole VLPL
  family: accepted by Alexander on 2026-12-06 (his words); the in-place scheme is how "no breeding" is met. ctest pion_decay_*
  (tests/pion_decay.py, tests/muon_products.py), parts of tests/mpi.sh.
  Motivation: plasma acceleration of muons / pions (CERN mini-workshop March 2027, AWAKE). Alexander, 2026-12-06:
  the beam-driven tapered case is continued in QUARZ (no laser there), not here. The example holds a
  500 MeV muon in one wake bucket behind a 1 GeV, 5 nC electron driver by a falling density n(z) ~ 1/xi(z)^2
  (Pukhov & Kostyukov, PRE 77, 025401 (2008), for a driver at c). Driver emittance, bucket number and design
  gradient of the example are Claude's choices for a demonstration, not Alexander's 2023 set-up: ask him.
  Known limit: a slow bunch with its own space charge needs Delta (1/beta - 1) << sigma_z (README).
- **File lasers far from the axis** (branch `lasy-far-field`, 2026-12-22): the inverse Hankel transform of
  `LaserFileField` was a sum on uniform kappa with Gregory end weights; its end-point error at kappa = 0 grows with
  r. Measured for a pulse with w0 = 8 um (file radius 40 um, dr = 0.2 um) one Rayleigh length before focus: 1.4e-2 of
  the peak at r = 30-40 um, 1.0e-2 at 60-80 um where the field is zero (orders 1, 2: 8e-3, 1e-3); near the axis
  2e-4. It affected every propagated file laser (`file_z` != 0, `inject = boundary`), not a file used at its own
  plane. Now a Fourier-Bessel series (kappa_p = j_(nu,p) / Rb, Rb = 2 (Rf + Rn), per azimuthal order; same method
  as in QUARZ): 7e-7 and 1e-10; the rest is the interpolation of the file, second order in its dr. Run time of the
  boundary injection unchanged (14.0 s against 14.9 s, flying focus from a file, 24 threads: twice the wavenumbers,
  but the Bessel functions are computed once per |k|). ctest lasy part 5 (tests/test_laser_far.cpp).
