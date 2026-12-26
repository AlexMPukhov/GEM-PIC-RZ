<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/gempic-rz-logo-dark.svg">
    <img src="docs/logo/gempic-rz-logo-light.svg" alt="GEM-PIC-RZ: Galilean electromagnetic PIC in RZ" width="600">
  </picture>
</p>

# GEM-PIC-RZ

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23600178.svg)](https://doi.org/10.5281/zenodo.23600178)

Galilean electromagnetic particle-in-cell code in quasi-cylindrical geometry
(azimuthal modes), with free-hand non-uniform grids along r, ζ and z: the
step is given at reference points and interpolated linearly in between. The
scheme is described in A. Pukhov, [arXiv:2610.31622](https://arxiv.org/abs/2610.31622)
(see "Citing GEM-PIC-RZ" below). This project grew out of
a single-file prototype (not included). Two discretization errors of the
prototype have been corrected (see "Corrections"), so results with particle
bunches differ from the prototype.

## Citing GEM-PIC-RZ

If you use GEM-PIC-RZ, please cite the paper

> A. Pukhov, *GEM-PIC-RZ: a Galilean electromagnetic particle-in-cell code in quasi-cylindrical geometry with
> nonuniform grids*, [arXiv:2610.31622](https://arxiv.org/abs/2610.31622) (2026),

and the method paper: A. Pukhov, N. Elkina, and T. Wilson, *Galilean electromagnetic particle-in-cell code*,
[J. Comput. Phys. **567**, 115331 (2026)](https://doi.org/10.1016/j.jcp.2026.115331).
For the code itself: A. Pukhov, *GEM-PIC-RZ*, Zenodo, [doi:10.5281/zenodo.23600178](https://doi.org/10.5281/zenodo.23600178) (all versions;
version 1.0.0: [doi:10.5281/zenodo.23600179](https://doi.org/10.5281/zenodo.23600179); version 1.1.0:
[doi:10.5281/zenodo.25082151](https://doi.org/10.5281/zenodo.25082151)).
`CITATION.cff` has the machine-readable form (GitHub: "Cite this repository").

The code is released under the BSD 3-Clause License (`LICENSE`). Version: `gempic_rz --version`.

## Build

```
cmake -S . -B build && cmake --build build -j     # or simply: make
cd build && ctest                                 # or: make test
```

C++17 is required. MPI (any implementation) and the HDF5 C library, version 1.12 or newer, are optional (HDF5 output; point `HDF5_ROOT` to the installation; a serial or a parallel build of HDF5 both work); there are no other external libraries. `-DGEMPIC_NATIVE=OFF` builds without `-march=native`.

GPU build (NVIDIA, CUDA toolkit 12 or 13; only plain `nvcc` is needed, no Kokkos. See
[`docs/gpu.md`](docs/gpu.md) for installing nvcc without root rights, e.g.
`sh tools/install_cuda_pip.sh`):

```
cmake -S . -B build-gpu -DGEMPIC_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=native   # or 80 (A100), 90 (H100), ...
cmake --build build-gpu -j
cd build-gpu && ctest                         # includes regression_cuda and physics_cuda on the GPU
make CUDA=1 CUDA_ARCH="-arch=sm_80"           # the same with the plain Makefile
```

## Run

```
build/gempic_rz examples/lwfa_witness.deck
build/gempic_rz examples/lwfa_witness.deck --check              # check the deck, print the summary
build/gempic_rz examples/lwfa_witness.deck laser.a0=2.5 output.dir=a0_2.5
build/gempic_rz --template > my.deck                            # annotated starting point
OMP_NUM_THREADS=8 build/gempic_rz my.deck numerics.backend=openmp  # CPU threads
build-gpu/gempic_rz my.deck                                     # GPU (default backend of a GPU build)
mpirun -np 16 build/gempic_rz my.deck                           # MPI: 16 ranks along zeta
gnuplot -e "step=50; dir='lwfa_witness'" tools/plot_maps.gp     # maps_00050.pdf
build/gempic_rz my.deck output.format=hdf5                      # results in data_NNNNN.h5
build/h5_extract diag/data_00050.h5 lineout 2.0 90              # E, B at r = 2 um, phi = 90 deg
build/h5_extract diag/data_00050.h5 energy                      # field energy and its zeta-Nyquist part
build/gempic_rz my.deck output.checkpoint_every=100             # checkpoints for restarts
build/gempic_rz my.deck --restart latest                        # continue from the newest one
python3 tools/gempic_gui.py my.deck                             # GUI in the web browser (see below)
```

### GUI

`tools/gempic_gui.py` is an optional graphical front end for desktop and notebook runs, like the one of
QUARZ. It is a small local web server (Python standard library, numpy, and h5py for the HDF5 frames) and
a page without external dependencies, so it works offline:

```
python3 tools/gempic_gui.py examples/lwfa_witness.deck            # opens the browser
python3 tools/gempic_gui.py my.deck --no-browser --port 8766       # remote: ssh -L 8766:127.0.0.1:8766 host
```

- **Deck:** editor with the example decks, Save, Check (`gempic_rz deck --check`), extra command-line
  overrides that are not saved in the deck.
- **Run:** threads (`numerics.backend = openmp` for more than one), MPI ranks, Stop, the log and the progress.
  The deck is checked first; a deck with errors is refused with the message.
- **Live frames:** the GUI adds `hdf5` to `output.format` (and sets `output.every` if "frames every" is
  given) on the command line; the deck file is not changed. Every output step then writes
  `data_NNNNN.h5` (written as `.tmp` and renamed, so a frame is never read half-written).
- **Plots:** 2D map in the plane y = 0 (x = +r at φ = 0, x = −r at φ = π) of E_x, E_y, E_z, B_x, B_y, B_z
  (code units m c ω₀/e, m ω₀/e) and of n_e/n₀, Z n_i/n₀, with a robust colour range; click to set the
  cuts along ζ (at x) and across (at ζ); frame slider and playback; the bunch table `bunches.txt`
  (energy, spread, charge, sizes, emittances against z). Finished runs can be browsed the same way.
- **Fields:** built from the modes as the particle gather does (staggered faces and centres, regular
  values on the axis). The test `gui` compares them with the code's own axis and map output to the
  print precision of those files, runs a 2-rank MPI run through the GUI, and checks the token and the
  error handling. Without h5py, or with a build without HDF5, the GUI shows the text maps
  `map_NNNNN.txt` (E_x, E_z, densities).
- **Security:** the server listens on 127.0.0.1 only, and every request needs the random token in the
  URL it prints.

## Input deck

The input is a structured ASCII deck with one block per kind of object:

```
constants{ ... }    named values for expressions       (optional)
grid     { ... }    gridding, modes, window, steps     (once)
laser    { ... }    one block per laser pulse          (0 ... N)
plasma   { ... }    background plasma profile          (0 or 1)
ion      { ... }    one block per mobile ion species   (0 ... N)
bunch    { ... }    one block per particle bunch       (0 ... N)
undulator{ ... }    one block per undulator section    (0 ... N)
output   { ... }    diagnostics                        (optional)
numerics { ... }    algorithm parameters               (optional)
```

- **Units:** values are given in physical units (`um`, `fs`, `cm^-3`, `pC`, `MeV`, …) or in normalized code units (`k0^-1`, `n_c`). A dimensional value without a unit is an error.
- **Error messages:** unknown keys, a unit of the wrong kind, and missing or conflicting keys are reported with file and line number.
- **Functions:** profiles can be given as expressions, as in HiPACE++ and QUARZ: the plasma density
  `density_function(x, y, z, r)`, the laser `profile_function(r)` and `envelope_function(zeta)`, the bunch current
  `profile_z(zeta)` and energy chirp `gamma_function(zeta)`, its transverse profile `profile_r(x, y, r, zeta)` and mean
  momenta `ux_function`, `uy_function` (rings, helical orbits), and an undulator taper `K_function(z)`. Expressions accept
  numbers with units (`r / (20 um)`), the usual functions and operators, and the named values of the block
  `constants`; any single value of the deck may be an expression of them (`waist = "2 * w0"`). See
  [Functions and expressions](docs/input_deck.md#functions-and-expressions).
- **Profiles from files:** the plasma or gas density n(z) or n(r, z) can be read from a text table or an openPMD
  mesh (`density_file`, see [Density profiles from files](#density-profiles-from-files-gas-jets-hydro-codes)).
- **Named blocks:** a name may follow the block type, `bunch witness { ... }`, `laser drive { ... }`; it addresses the
  block on the command line (`"bunch witness.charge=20 pC"`) and is the species name of a `bunch` or `ion`. This is
  the common input form of the VLPL family of codes (VLPL, GEM-PIC-RZ, QUARZ).
- **Reference:** all keys, units and defaults are listed in [`docs/input_deck.md`](docs/input_deck.md).

| example | shows |
|---|---|
| `examples/lwfa_witness.deck` | LWFA with an external witness bunch on a free-hand radial grid (the prototype's default case) |
| `examples/fel_sase.deck` | compact high-gain FEL (SASE from the macroparticle noise): gain length against Ming Xie |
| `examples/undulator_emission.deck` | coherent spontaneous emission of a short bunch in a planar undulator (λ_r resolved on the ζ grid) |
| `examples/lwfa_flexgrid.deck` | the same on free-hand grids along ζ and z (fewer slices and steps, small steps in the up-ramp) |
| `examples/function_profiles.deck` | profiles as functions: density up-ramp and channel, super-Gaussian laser with a sin² envelope, ramped and chirped witness |
| `examples/pwfa_driver_witness.deck` | beam-driven wake with drive and witness bunches, flat-top witness, m = 0 only |
| `examples/two_pulses_channel.deck` | two laser pulses (focused drive pulse, circularly polarized 2nd harmonic), parabolic channel, trapezoidal profile |
| `examples/ion_collapse.deck` | mobile hydrogen ions collapsing inside a dense electron bunch (Rosenzweig et al. 2005) |
| `examples/chain_lwfa_fel/` | chained run: down-ramp injection (FBPIC) → acceleration → plasma lens, chicane and helical undulator (GEM-PIC-RZ), openPMD hand-off between the stages (README there) |
| `examples/gas_jet/` | LWFA in a gas jet whose density profile is read from a file (`plasma.density_file`): sample tables n(z) and n(r, z) in cm⁻³ |
| `examples/ionization_injection.deck` | ionization injection: N⁵⁺ dopant field-ionized to N⁶⁺/N⁷⁺ by an a0 = 2 pulse (ADK, NIST energies) |
| `examples/dwa_proton_microbuncher/` | dielectric wakefield structure (quartz-lined copper tube, Petrenko & Sheinman, RuPAC 2016): 600 MeV, 5 nC drive beam in a tapered FODO channel (BBU), proton microbuncher, chicane and proton "klystron"; deck generator `make_deck.py` (README there) |
| `examples/muon_taper/` | a 500 MeV muon (or pion, with decay) behind a 1 GeV, 5 nC electron driver in a plasma whose density falls along z, n(z) ∝ 1/ξ(z)², so that the slow muon stays in one bucket of the wake; deck generator `make_deck.sh`, `run.sh`, `plot.py` (README there) |

## Agent skill

The repository ships two [agent skills](https://agentskills.io) in [`skills/`](skills/): instructions that AI
coding agents load on demand, so that an agent can build the code and write, check, run and debug input decks
without being told how. The format (`SKILL.md` with a YAML header, plus `references/`, `scripts/`, `examples/`) is an
open standard that is read natively by Claude Code, OpenCode, Codex, Cursor, Gemini CLI, Goose, Cline, Qwen Code,
OpenHands and others, with commercial or open models.

```
npx skills add AlexMPukhov/GEM-PIC-RZ          # the `skills` CLI (skills.sh, needs Node.js): choose skills and agents
```

Without Node.js copy the two folders `skills/gempic-rz-setup` and `skills/gempic-rz-simulation` into the skill
directory of the agent (`.agents/skills/` in a project for OpenCode, Codex, Cursor and Gemini CLI, `.claude/skills/`
for Claude Code, or the user-wide `~/.claude/skills/`, `~/.config/opencode/skills/`, `~/.agents/skills/`). Then ask
for a simulation in plain words, e.g. "LWFA, a0 = 2, 800 nm, n = 1e18 cm^-3, 2 mm".

| skill | content |
|---|---|
| `gempic-rz-setup` | clone, build (cmake or make), ctest, the backends (serial, OpenMP, MPI, CUDA), where the output goes, cluster jobs |
| `gempic-rz-simulation` | helps the user run the code for a physics problem: which code fits, the questions to ask and the choices to discuss, then the deck (the agent does not modify the source); structure of a deck, the rules for resolution, box and radial grid, what the code can and cannot model, verification steps (`--check`, warnings, smoke run), diagnostics and plotting, a debugging table; the complete deck reference; six example decks (plain LWFA, LWFA with witness, PWFA, SASE FEL, undulator emission, LASY laser); helper scripts (plasma numbers and starting values of the grid, quick-look plot, LASY file) |

The skills cannot drift from the code: the deck reference and four of the example decks in the skill are copies of
`docs/input_deck.md` and `examples/` (`sh tools/sync_skills.sh` after editing those), and the ctest `agent_skill`
checks the format, the copies, every deck key the skill names against the parser and the reference, and runs every
deck of the skill for 3 steps with the real executable. Details and the result of the trial with a fresh agent:
[`docs/agent_skill.md`](docs/agent_skill.md).

## Source layout

| file | content |
|---|---|
| `src/deck.*` | generic parser: blocks, `key = value`, lists, strings, comments, line numbers, command-line overrides |
| `src/units.*` | unit table and conversion to code units |
| `src/beam_import.*` | reading particle beams from openPMD and native HDF5 files |
| `src/density_file.*` | plasma / gas density profiles from files: text tables and openPMD meshes, n(z) or n(r, z), interpolation |
| `src/laser_file.*` | lasers from LASY / openPMD envelope files: reader, azimuthal modes, exact propagation (Hankel + FFT), envelope → R |
| `src/h5read.hpp` | small read-only HDF5 helper shared by the importers |
| `src/expr.*` | function parser: expressions of the deck (profiles, constants) compiled to a stack program |
| `src/config.*` | typed structures `GridConfig`, `LaserConfig`, `PlasmaConfig`, `BunchConfig`, `OutputConfig`, `NumericsConfig`; reading, validation, summary |
| `src/atomic_data.*` | NIST ionization energies of all charge states of 21 elements, standard atomic masses |
| `src/ionization.*` | ADK tunnel-ionization rates per level (SI reference function and code-unit tables) |
| `src/mapping.*` | free-hand grid mapping: step given at reference points, linear in between (analytic, used for r, ζ and z) |
| `src/grid.*` | staggered non-uniform radial grid, interpolation weights |
| `src/external.hpp` | external fields acting on the particles: undulators, quadrupoles, plasma lenses, solenoids |
| `src/analytic_laser.hpp` | analytic laser pulses in any direction (block `analytic_laser`): field at the particles, sub-stepped streaming and beam push |
| `src/eigen.*` | symmetric tridiagonal eigenproblem (initial fields of bunches with v < c) |
| `src/zgrid.hpp` | longitudinal grid of the window: slices, half-cells, location of particles, interpolation weights of the R equation |
| `src/fields.hpp` | mode fields and currents |
| `src/solver.*` | tridiagonal field update per slice and mode (matrices per distinct half-cell length and step); pentadiagonal with the per-mode implicitness `numerics.theta_stiff` |
| `src/dielectric.cpp` | the slice equations with a dielectric ε(r): polarization current, coupled pentadiagonal (B_z, E_z) system per mode |
| `src/bloch.hpp`, `src/bound.*` | bound electrons: Maxwell–Bloch step of a V-type atom per node, the medium on (centres × angles), its current to the modes |
| `src/smoothing.*` | radial smoothing of the plasma sources (`plasma.smooth_length`): vector and scalar filters (1 − a²∇²)⁻¹ that commute with the discrete divergence |
| `src/particles.hpp` | particle record, Boris pusher |
| `src/radiation.hpp` | radiation reaction of the beam list: photon statistics, zero-inflated Gamma sampler |
| `src/simulation.*` | laser and bunch initialization, plasma loading, pushers, deposition, time step (serial reference) |
| `src/engine.*` | parallel engine (GPU / OpenMP): the time step as kernels, device-resident state |
| `src/pipeline.*` | MPI: domain decomposition along ζ, pipelined in the steps; diagnostics and output on rank 0 |
| `src/comm.*` | thin MPI layer (packed messages; a single-rank stub without MPI) |
| `src/portable.hpp`, `src/hd.hpp` | portability layer: memory, kernel launchers, teams, atomics, counter-based RNG, complex numbers |
| `src/diagnostics.cpp` | console output, `bunches.txt`, axis/map/particle files |
| `src/output_hdf5.cpp` | HDF5 output (`data_NNNNN.h5`), openPMD output, LASY envelope files, checkpoints (`checkpoint_NNNNN.h5`) and restart |
| `src/main.cpp` | command-line driver |
| `tests/test_deck.cpp` | about 230 checks (the number depends on the build options): parser, units, configuration, backends, output format, free-hand mapping and ζ/z grids, ion and ionization blocks, error messages, deposition shape, NIST table, ADK = Landau rate; all example decks must be valid |
| `tests/test_adk.cpp` | ctest `adk`: `AdkRates` with orbital quantum numbers against the analytic standard ADK (Rb 5s, 5p₁/₂, 5p₃/₂ at 0.003–0.02 E_a, 1.5e-14), hydrogen against the Landau rate, the ion-species prefactor unchanged |
| `tests/regression.*` | runs `tests/regression.deck` (laser, plasma, mobile H ions, witness) and compares with `tests/reference/`, for every backend |
| `tests/physics.*`, `tests/check_physics.cpp` | bunch self-field in vacuum against Gauss's law (stretched and free-hand radial grid, free-hand ζ grid); a γ = 100 bunch keeps its energy in its own field; ion collapse against a test-ion model; field ionization of H and N⁵⁺→N⁷⁺ against the ADK rate equations |
| `tests/analytic_laser.sh`, `tests/test_analytic.cpp` | analytic laser pulses: field against the grid-laser formula, the solver-propagated grid laser and the vacuum Maxwell equations; drift of an electron born at rest; beam push against RK4; ionization yields against ADK (also with the carrier unresolved by the grid); localized ionization in a beam-driven wake; backends = serial |
| `tools/h5_extract.cpp` | reads the HDF5 files and the native records of the openPMD files: tables of axis, map, beam, field line-outs (also an example reader) |
| `tools/gempic_gui.py`, `tools/gempic_gui.html` | GUI: deck editor, run control and live plots in the browser (see "GUI"); test `tests/gui.sh`, `tests/gui_check.py` |
| `tools/openpmd_rectilinear.py` | Python reader of openPMD meshes on regular and rectilinear (non-uniform) grids: GEM-PIC-RZ, QUARZ, and VLPL-RZ (stretched radial grid in `rippic_r_nodes`; ctest openpmd_vlpl_nodes). Use it for every hand-off from another code |
| `tests/hdf5.sh` | HDF5 files read back against the text output (double and single precision) |
| `tests/flexgrid.sh`, `tests/flexgrid.deck` | free-hand ζ and z grids: constant-step tables = uniform grid; parallel backend = serial; restart, also with a new z grid |
| `tests/radiation.sh` (+ `.deck`, `.py`, `radiation_chicane.deck`, `radiation_extra.py`) | radiation reaction of the beam list: wiggler (Landau–Lifshitz, Sokolov–Ternov), planar undulator (radiation-integral variance), thin chicane (zero-loss probability) |
| `tools/undulator_diffusion.py` | quantum diffusion in an undulator from the classical radiation integral over all harmonics (reference of the undulator factor) |
| `tests/undulator.sh`, `tests/undulator.deck` | undulator radiation: energy, spectrum and slippage against the far-field radiation integral (`tools/undulator_radint.py`) |
| `tests/smoothing.sh` | `plasma.smooth_length`: a → 0 gives the reference, the axis density spike is capped, the fields ahead of the bubble back hardly change, parallel backend = serial |
| `tests/flying_focus_beat.sh` | flying focus of two luminal Bessel components (J0 + J1 e^{±iφ}; circular polarization with both helicities in m ≤ 1, linear with m = 2) against the analytic field: E_x in the plane y = 0 and the intensity maximum that turns around the axis (`check_physics ffbeat`) |
| `tests/lasy.sh`, `tests/lasy_files.py`, `tests/test_laser_far.cpp` | LASY files: import against the built-in Gaussian (thetaMode, cartesian, circular), exact propagation (at every radius against the angular spectrum), export and re-import (read by LASY if installed), boundary injection against the built-in flying focus |
| `tests/energy_spread.sh`, `tests/energy_spread.py` | dE/E of `bunches.txt` against the particle data (two-pass, extended precision): γ = 1000, dE/E from 0 to 2 × 10⁻⁵, the printed value must be the rounded reference |
| `tests/long_wake.sh`, `tests/long_wake.deck` | long linear plasma wake (`numerics.predictor`): k_p amplitude of the on-axis E_z against the linear theory, no growth from step to step; the old prediction (`level`) must grow, per backend |
| `tests/quad_edges.sh` | element edges inside the sub-steps of the beam push: a FODO of six quadrupoles with the edges off the 5 mm sub-steps and a hard-edge solenoid against the linear optics of `tests/transport_expect.awk` (README "Corrections", item 10) |
| `tests/proton.sh` | proton bunches (400 GeV): energy in `bunches.txt`, quadrupole and plasma lens with the gradients scaled by Bρ against the linear optics of `tests/transport_expect.awk` (planes swapped by the positive charge) |
| `tests/muon.sh`, `tests/muon_wake.deck`, `tests/muon_decay.deck`, `tests/muon_orbit.awk` | muons and pions (`bunch.species`, `bunch.particle.mass`, `bunch.decay`): test bunches in a linear plasma wake against the 1D equations of motion of the heavy mass (slip through two plasma periods, energy oscillation), µ⁺ against µ⁻, mass + charge number against the named species, decay against exp(−z/(βγcτ)), deck errors |
| `tests/pion_decay.sh`, `tests/pion_decay.deck`, `tests/pion_decay.py`, `tests/muon_products.deck`, `tests/muon_products.py` | decays with the charged product followed (`bunch.decay_products`): π → µ ν (two-body kinematics, flat lab spectrum, largest angle, decay law), µ → e ν ν̄ (Michel spectrum in the muon frame, boosted lab spectrum, electrons below `vz_min`), the chain π → µ → e against the Bateman populations, conserved number of macroparticles, engine = serial |
| `tests/cherenkov.sh` | numerical Cherenkov: ζ-Nyquist field energy of a relativistic bunch in vacuum and in plasma, with and without the beam filter |
| `tests/azimuthal_copies.sh` | `bunch.azimuthal_copies`: a centred bunch loaded with 4 turned copies keeps the mode m = 1 at round-off (on-axis E_x 1e-14 against 3e-5 for random loading) with the same wake, charge and size; an offset bunch has its centroid at (x0, y0) |
| `tests/chain.sh`, `tests/chain_fel.deck` | chained runs: openPMD hand-off (moments of the selected beam against python on the stage-1 file), thin chicane on the particle data (shift R56 δ − delay), FEL power growth in the reduced undulator stage; ctest `mpi_chain`: stage 2 on 2 MPI ranks = 1 rank |
| `tests/bunch_zstart.sh` | `bunch.z_start`: a bunch loaded later in the run (with its self-field) equals the same bunch loaded at z = 0, to rounding |
| `tests/thin_ring.sh`, `tests/thin_ring.py`, `tests/thin_ring.deck` | thin, intense, low-γ ring (`beam_consistent`, `theta_stiff`): static and prescribed-expansion rings at γ = 10⁶ against the exact field relations; a 10 kA, γ = 50 ring at rest and on matched orbits in a plasma lens against a long-beam shell model, per backend |
| `tests/stiff_partition.sh` | `theta_stiff` in the parallel engine with the partition method (team-parallel solves on the GPU; pentadiagonal matrix as the product of two shifted tridiagonal ones, real and complex shifts): regression deck with `theta_stiff` = 1 and 0.3 against the serial banded LU (1e-6 relative), per backend and in the GPU emulation |
| `tests/trap_return.sh` | electrons that quiver across `numerics.trap_gamma` (steep pulse, \|a\| = 7): short-wavelength E_x against the run with `trap_gamma = 1000`, and the run-time warning; the same warning on 3 MPI ranks |
| `tests/trap_split.sh` | splitting of heavy trapped macroparticles (`numerics.trap_max_charge`): a limit of 10⁹ pC = `off` (identical), the pieces against the unsplit run (count, total charge, centre of charge, momentum), equal charges on one ray within one cell, serial = OpenMP = GPU emulation, MPI pipeline (1 rank identical, 3 ranks, 3 ranks on the device), the `auto` limit against an independent value |
| `tests/band_partition.sh` | pentadiagonal solves of the parallel engine by the block partition method (2 × 2 blocks, team-parallel on the GPU): `plasma.smooth_length`, `numerics.beam_smooth_length` (regression deck) and the dielectric slice matrices (dielectric-lined tube, m = 0, 1) against the serial banded LU (1e-6 relative), per backend and in the GPU emulation |
| `tests/solver_source.cpp` | field solver driven by a prescribed source (no particles): smooth m = 2 currents at 2k (j_z; transverse current of an offset beam at K = −k_u) against a 4× finer radial grid; the deposition weights of `Simulation::deposit` against the exact azimuthal projection (differences only in the first cells near the axis, second order in dr); no spurious radial structure at 1.0 < \|k_r\| < 1.6 µm⁻¹. Also a tool: `solver_source <dr_um> <z\|a\|b> <K/k_u> <steps> <out.txt>` writes one profile |
| `tests/cone_grid.sh` | `--check` warning for undulator harmonic cones the radial grid turns back: θ and k_⊥ for h = 1–3 of `benchmarks/harmonics/fel.deck` against the cone formula (10⁻³), the stretching (40 µm) and cutoff (51.5 µm) radii of the h = 2 cone, the cutoff beyond 100 µm with dr = 1 µm to 100 µm, no warning on a uniform 0.5 µm grid |
| `tests/mpi_events.sh` | MPI synchronization points: `bunch.z_start` and a thin chicane on 1–4 ranks (also mean-field push, restarts, device march) = serial |
| `tests/mpi.sh` | MPI: one-rank pipeline = serial; 2–4 ranks against serial (also `beam_field = mean`); restarts across rank counts; wall-time stop |
| `tests/restart.sh` | interrupted + restarted run against the uninterrupted run (checkpoint file, wall-time stop) |
| `tools/install_cuda_pip.sh` | installs nvcc + CUDA runtime from PyPI into a user directory (no root) |
| `tools/compare_columns.cpp` | numeric comparison of ASCII tables (used by the regression test) |
| `tools/plot_maps.gp` | gnuplot → PDF: E_z and density maps, on-axis lineout |
| `skills/` | agent skills (`gempic-rz-setup`, `gempic-rz-simulation`): `SKILL.md`, references, example decks and helper scripts for AI coding agents (see "Agent skill") |
| `tools/sync_skills.sh` | regenerates the copies of `docs/input_deck.md` and of the example decks inside the skills (`--check`: compare) |
| `tests/agent_skill.sh` | ctest `agent_skill`: skill format, copies in sync, deck keys named in the skills against the parser and the reference, deck snippets and all decks of the skills run with the executable |

## Lasers from and to LASY files

GEM-PIC-RZ reads and writes laser pulses as [LASY](https://github.com/LASY-org/lasy) envelope files (openPMD,
mesh `laserEnvelope`), so a pulse can be prepared in LASY (measured data, axiparabola or flying-focus optics,
chirps, aberrations), passed between codes, and handed from one stage to the next. Details and all keys:
[`docs/input_deck.md`](docs/input_deck.md#lasers-from-lasy--openpmd-envelope-files-file).

```
laser  { file = axiparabola_00000.h5; zeta_center = 60 um; file_z = 2 mm; inject = boundary }
output { lasy = true }                    # diag/lasy/laser_NNNNN.h5 at z_end, readable by LASY
```

- **No conversion needed:** in GT2 a level s is the plane z = s and its slices are the times t = s − ζ at which the
  fields pass it. That is exactly LASY's representation (the envelope at a plane versus time), so a file is a level
  of the code, with all its spatio-temporal structure and its absolute carrier phase.
- **Import:** at the file's plane the envelope is interpolated; at another plane (`file_z`) it is propagated
  exactly, per azimuthal mode (Hankel transform, exact for the interpolant; its inverse a Fourier–Bessel series, without
  background far from the axis) and frequency (FFT), in vacuum or a
  uniform plasma. Thetamode (any number of modes) and cartesian files.
- **Boundary injection** (`inject = boundary`): the field is also fed through the radial absorber layer at every
  step (total field / scattered field, as the `flying_focus` block), so converging waves of real optics come in from
  the side over the whole length. This is open task 6 of the flying-focus handover.
- **Export** (`output.lasy`): the forward field at the plane z = s, demodulated at ω_L and projected on its
  dominant polarization, in LASY's layout.
- **Checks** (ctest `lasy`): built-in Gaussian vs the same pulse from a file (1.2·10⁻⁴ of the peak), exact
  propagation vs the paraxial Gaussian (0.1 % in the peak), export → re-import (7·10⁻⁴), and the luminal Bessel
  pulse of the `flying_focus` block given as a file with `inject = boundary` vs the built-in flying focus after
  0.3 mm (peak 0.25 %, rms 1.3·10⁻³). Propagated field at every radius vs the exact angular spectrum, orders 0–2, up to
  three Rayleigh lengths: 4.3·10⁻⁴ of the peak for dr/w = 1/40, second order in dr; 1·10⁻¹⁰ outside the pulse. LASY reads the exported files. All backends give the same fields.

## Density profiles from files (gas jets, hydro codes)

The density of the plasma, or of the gas of an `ion` block with `profile = own`, can be read from a file
instead of being written into the deck: a measured gas-jet profile (interferometry, Abel inversion), a fluid
simulation of a nozzle, or the result of a hydrodynamic code that is handed to the PIC run. Details and all
keys: [`docs/input_deck.md`](docs/input_deck.md#density-profile-from-a-file-density_file).

```
plasma { density = 3e18 cm^-3;  density_file = jet_axis.txt;  r_max = 19 um }
```

```
# geometry = z                    # geometry = rz                  (jet_axis.txt: n(z);  jet_rz.txt: n(r, z))
# columns  = z[mm]  n[cm^-3]      # columns  = z[mm]  r[um]  n[cm^-3]
0.00     0                        0.00     0      0
0.05     2.0e17                   0.00     5      0
...                               ...
```

- **One format for several codes** ([`docs/density_file.md`](docs/density_file.md)): the header of the file
  defines the geometry (`z`, `rz`, `xz`, `xyz`), the units and the grid. GEM-PIC-RZ reads n(z) on the axis and
  n(r, z) on a rectilinear grid; Cartesian and 3D files are for the 3D codes and are rejected here.
- **Carriers:** a text table, with the coordinates in columns or with the axes in the header and the values
  alone as data (uniform or explicit axes); or an openPMD mesh (HDF5) with the axes z, or r and z, regular or
  with explicit coordinates ([rectilinear meshes](docs/openpmd_rectilinear.md)).
- **Transverse function:** a file with n(z) may carry the transverse shape, `# transverse = "exp(-(r / (50 um))^2)"`
  (a function of r, x, y), so that the file alone defines the target.
- **Absolute density or factor:** the unit in the file decides. A density in `cm^-3` or `m^-3` (openPMD:
  `unitDimension` L⁻³) is used as it is; `density` is then only the reference n0 of the outputs. A density
  without unit is a factor on `density`.
- **Use:** linear interpolation in z and r; zero outside the file (`file_outside = hold`: the edge values);
  `file_z` shifts the file along z. `z_points` (and, for n(r, z) or a file with a transverse function, `radial_profile`) cannot be
  combined with the file; `r_max` and `density_function` still apply.
- **Start-up checks:** the summary prints the range of the file against the run and the peak density. Negative
  or non-finite values and files outside the run are errors. A file cut where the density is above 1 % of its
  peak, and gradients shorter than 4 steps or radial cells, give warnings.
- **All backends, MPI, restart:** the profile only enters the loading of the fresh plasma at the front of the
  window, which is the same code in every path; every MPI rank reads the file, and so does a restart.
- **Checks** (ctest `density_file_<backend>`, `tests/mpi.sh`), against the same profile
  written in the deck, on the regression case (laser, up-ramp, H⁺ ions, witness; 4 steps): a file with the points of
  `z_points` / `z_values` gives the identical run (difference 0, serial and OpenMP); the ramp in cm⁻³ over µm, in
  the grid layout in m⁻³ with `file_z`, n(r, z) in both layouts and as openPMD meshes (regular thetaMode,
  rectilinear in m⁻³) against `density_function`, and n(z) with a transverse function (Gaussian; x-dependent)
  against the table times that function agree within 10⁻⁶ relative; a smooth Gaussian jet sampled on 321 × 161
  points differs from its function by 1.0·10⁻⁴ (E_x), 1.2·10⁻⁴ (E_z) and 2.5·10⁻⁴ (n_e) of the peak on the axis
  (linear interpolation); a restart equals the uninterrupted run; 21 faulty files and combinations are rejected
  with a message. The GPU emulation build gives the same; MPI: 1 rank pipelined identical, 3 ranks and a
  3 → 2 rank restart equal the serial run.
- **Example:** `examples/gas_jet/` (deck, `jet_axis.txt`, `jet_rz.txt`, `jet_gauss.txt`).

## MPI: domain decomposition along ζ

`mpirun -np P gempic_rz run.deck` splits the ζ-window into P blocks of
consecutive slices. Rank P−1 is at the front, rank 0 at the rear. MPI is
found automatically by CMake and by the Makefile (`mpicxx`).

**Launcher check.** If the launcher starts several tasks but MPI sees only one rank (e.g. `srun` with an MPI
library built without Slurm/PMIx support, or a build without MPI), every task would run the whole deck and
overwrite the files of the others. GEM-PIC-RZ then stops at once with exit code 1 and the message "the launcher
started N tasks, but MPI sees only one rank" (it compares `OMPI_COMM_WORLD_SIZE`, `PMI_SIZE` or
`SLURM_STEP_NUM_TASKS` with the MPI size). Use `mpirun -np P` in that case. ctest `launch_guard`.

**Pipeline in the steps.** Within one step s⁰ → s¹ the ζ-march is sequential,
from the front of the window to the rear. A ζ-decomposition therefore runs as
a pipeline: rank q computes step k while rank q+1 already computes step k+1.

- **Efficiency:** about N_steps / (N_steps + P − 1) for equal blocks. The streaming plasma loads every slice equally.
- **Block size:** at least 4 slices per rank.

**Exchanges per step and rank (block [a, b)):**

| direction | when | content |
|---|---|---|
| front → rear | end of the step | slice a of the new level, the current prediction used at slice a (the R-correction needs exactly this value), beam currents deposited into the half-cells below a, the streaming particles (plasma, freed electrons, waiting particles), beam particles drifting into the next block (mid-push if necessary) |
| rear → front | after the first 3 slices | corrected R of slice b, the final slices b−2, b−1 and currents of half-cell b−1 (ghosts for the next step), currents of particles trapped at slice b−1 into half-cell b, copies of the beam particles in half-cell b−1 |

- **Halo copies:** the receiving rank pushes these copies of the rear rank's beam particles itself, a small redundant computation, so that its prediction of the beam current below its block is complete.
- **Beam ownership:** a beam particle belongs to the rank of the upper half-cell of its deposition.
- **Mean-field beam push** (`numerics.beam_field = mean`, the default with undulators): the second push of the beam
  in (F⁰ + F¹)/2 needs F¹ below the block, which the rank behind computes later. Each rank therefore does the second
  push of step k at the start of step k+1, after the exchanges above have brought F¹ below its block (rear → front)
  and the second-push results of the rank in front (front → rear, with the next end-of-step message). It runs from
  the front to the rear like the first push, with the same halo copies and continuation on the rank behind; a tag
  on every beam particle pairs its two pushes across ranks, so that the rule of the serial code holds (a particle
  the second push would lose keeps its first-push state). The output of step k follows its second push; the last
  step takes one extra exchange.
- **Synchronization points** (thin `chicane`, `bunch.z_start`): an event at the end of a step that acts on the whole beam stops
  the pipeline there. All ranks finish the step (with its second push for `beam_field = mean`), as at the end of a
  run; the beam lists and the random generator of the front rank are gathered on every rank, the event is applied
  as in the serial code (the bunch self-field is solved across the ranks, as at the start), every rank takes its
  ghost slices from their owners, the output of the step is written, and the pipeline starts again as after a
  restart from a checkpoint of that step. One such stop costs about one pipeline fill (P − 1 steps).

**Speed.** The ionization-injection example (20 steps) runs 1.90× faster on 2 ranks / 2 cores than serially: 51.2 s vs 97.2 s, as predicted by 2 × 20/21. The results are identical.

**Hybrid MPI + OpenMP.** With `numerics.backend = openmp` every rank pushes its streaming particles (plasma,
ions, freed electrons) slice by slice and its beam particles with OpenMP threads: contiguous chunks of the particle
list per thread, per-thread current buffers of the half-cell, freed electrons and the beam bookkeeping in the serial
order. One rank with 2 threads is as fast as the OpenMP engine (regression deck: 14.8 s vs 14.9 s; serial 25.7 s).
Run e.g. `OMP_NUM_THREADS=8 mpirun -np 4 --bind-to none gempic_rz run.deck numerics.backend=openmp` on 32 cores.
`tests/mpi.sh` checks 2 ranks × 2 threads against the serial run (regression deck, field ionization, undulator).

**Output.** Rank 0 finishes every step last. It collects the diagnostics of all
ranks and writes the console line, `bunches.txt`, `ionization.txt`, the
text/HDF5 files and the checkpoints, in the same format as a serial run. A
checkpoint can be continued with any number of ranks, or serially, and vice
versa. The wall-time limit is decided by the front rank and passed down the
pipeline. All ranks then stop at the same step and write a checkpoint (exit
code 3).

**Validation (`tests/mpi.sh`, ctest `mpi_pipeline`):**

- **One rank:** the pipelined step (`GEMPIC_PIPELINE=1`) is identical to the serial step.
- **2, 3, 4 ranks:** agree with the serial run to rounding (1e-6 relative). In practice they agree to all printed digits on the regression deck, including a bunch centred on a block boundary.
- **Restarts:** checkpoint on 3 ranks → restart on 2 ranks → continuation serially; wall-time stop and `--restart latest` on 3 ranks.
- **Mean-field beam push:** the pipelined step on one rank is identical to the serial step; 2, 3, 4 ranks and a
  checkpoint on 3 ranks continued on 2 agree with the serial run to all printed digits (regression deck with
  `beam_field = mean` and beam filter 2: wake, trapping, absorber). The 4 kA beam in a planar undulator at λ_u/16
  (`tests/planar_step.sh` settings, 5 cm, the beam spans the 3 blocks): ε_nx = 0.0067 µm on 3 ranks as serially
  (`level`: 0.118 µm); `fel.txt` and `bunches.txt` agree to all printed digits.
- **Synchronization points (`tests/mpi_events.sh`, ctest `mpi_events`):** the witness of the regression deck
  loaded with `bunch.z_start` at step 2 into the wake: the pipelined step on one rank equals the serial run to all
  digits; 2, 3, 4 ranks, `beam_field = mean`, checkpoints before and after the loading (3 → 2 ranks) and the device
  march (GPU emulation, 3 ranks) agree with the serial run to all printed digits. A thin chicane (R56 = 100 µm,
  delay 10 µm) moves the chirped bunch of `tests/transport.sh` 10 µm back, across the block boundaries of 2–4 ranks:
  `bunches.txt` of every step and the axis fields before, at and after the chicane agree with the serial run to all
  printed digits, also with `beam_field = mean`, across checkpoints before and after the chicane (3 → 2 ranks) and on
  the device (GPU emulation, 3 ranks).
- **Hard case:** the ionization-injection example at a0 = 2.5 on 3 ranks (13 steps: trapping, re-streaming of 1936 particles, field ionization). `bunches.txt` and `ionization.txt` are identical to the serial run, and the axis fields agree to rounding.

**Current limits:**

- **Backend:** `numerics.backend = serial` runs the serial step on every rank; `numerics.backend = openmp` adds OpenMP threads on every rank (hybrid MPI + threads, `OMP_NUM_THREADS` threads per rank). `numerics.backend = cuda` runs the ζ-march of every block on a GPU (one GPU per rank, chosen by the node-local rank of the launcher, or the one GPU a task sees with `srun --gpus-per-task=1`): the beam push (`Engine::pushBeams`, also of the halo copies), the beam deposits and the filter across the block edges, then the streaming plasma, the field solves and the R corrections of the own slices as kernels (`Engine::marchBlock`), staged through the host for the messages. Level s⁰ and its currents stay on the device between the steps; the host uploads only the ghost slices from the rank behind, and the per-step diagnostics of the previous level are computed by a host thread while the device marches the next step (output and checkpoint steps synchronously). The mean-field second push (`numerics.beam_field = mean`) runs on the device as well: the pushes in (F⁰ + F¹)/2 (F¹ of the absorber layer before the absorber, as serially), the deposits and the filter. The host keeps the beam list and its bookkeeping (which particle stays, goes to the rank behind or returns to streaming, which push of a particle counts). Tested in the GPU emulation build (`GEMPIC_PIPELINE_ENGINE=1 gempic_rz_gpuemu ... numerics.backend=openmp`: the GPU code paths on CPU threads): 1–4 ranks, a restart from 3 to 2 ranks, the mean-field push, free-hand grids, field ionization, the flying focus and the FEL beam across 3 blocks agree with the serial run to all printed digits (`tests/mpi.sh`). On a real GPU (RTX 5090) one rank with the pipelined step (`GEMPIC_PIPELINE=1`) equals the serial run to all printed digits on the regression, FEL and flying-focus decks (`benchmarks/gpu/check_1gpu.sh`); on JUPITER (GH200) 1–4 GPUs equal the serial run (`benchmarks/jupiter/README.md`, with the strong-scaling series).
- **Memory:** every rank builds and stores the fields and currents only of its own block of slices and ghost slices
  (2 × beam-filter passes + 6 on each side); the particles are distributed as well. Nothing is built for the whole
  window on any rank at the start: lasers (also from LASY files), the flying focus and the bunch self-fields are
  computed per block (for bunches with v < c the solve along ζ runs across the ranks, with the arithmetic of the
  serial code), and a restart reads only the block of each rank from the checkpoint. The memory per rank therefore
  falls as 1/P, which makes long windows (XFEL, multi-period wakes) possible. The results are identical to those with
  the whole window on every rank (`GEMPIC_FULL_STORAGE=1`, testing). Example: `tests/regression.deck` with a 300 µm
  window (9400 slices) on 4 ranks: 0.43 GB per rank during the steps; the whole window on every rank needed more
  than 1 GB per rank and did not fit on a 4 GB machine.
- **Output without the whole window:** every output file (text, HDF5, openPMD, LASY, checkpoints) is written block
  by block: the datasets are created at their full size and filled with hyperslabs. Rank 0 receives the blocks of
  the ranks one after the other and never holds more than two of them (the next block supplies the one slice and
  half-cell that the interpolations need beyond a block). The files are the same as those of a serial run. In the
  example above, with HDF5, openPMD, text and checkpoint output, the largest rank needs 0.60 GB. Exception: the
  LASY export keeps R at its output radii for all time samples (its demodulation needs the whole time series of a
  radius); the beam list (bunches, trapped particles) is gathered on rank 0 for the files.

## GPU and multi-core backends

`numerics.backend` selects the implementation of the time step:

| backend | where | build |
|---|---|---|
| `serial` | one CPU thread: the reference implementation (`simulation.cpp`) | always |
| `openmp` | CPU threads (`OMP_NUM_THREADS`) | CPU build (default) |
| `cuda` | NVIDIA GPU | `-DGEMPIC_CUDA=ON` |

The parallel engine (`src/engine.cpp`) keeps fields, currents and particles in
device memory for the whole run. Per step:

- the beam list is pushed with one thread per particle;
- the ζ-march runs slice by slice, each slice with the predictor-corrector passes;
- per pass there are three kernels:
  - streaming push, deposition and ionization, with one thread per particle, atomic current deposition, and freed electrons appended through an atomic counter;
  - field solve, with one thread block per azimuthal mode: the radial operators are applied in parallel, and the tridiagonal solves use the Thomas/PCR partition method on all threads of the block (`numerics.tridiag`; Thomas in one thread on CPU threads);
  - slice preparation: the predictor and the |E| bound for ionization.

There are no host-device transfers inside the march. After each step, the fields,
densities and beam list are copied back for the diagnostics.

The kernels are written once, as lambdas, behind a thin portability layer (`src/portable.hpp`). The same source compiles with nvcc for the GPU and with a C++ compiler for OpenMP threads.

**Validation:**

- **`openmp`:** reproduces `serial` bit for bit, provided both are compiled without FMA contraction (`-DGEMPIC_NATIVE=OFF`). This was checked on the ionization-injection example at a0 = 2.5 over 20 steps: field ionization, self-trapping, and 10 750 particles returned from the beam list to streaming. With `-march=native` the compiler contracts the complex arithmetic of the two codes differently, so last-bit differences appear. They stay at rounding level on the regression deck (1200 axis values equal to 7 digits, on 1 and 2 threads) but grow in chaotic runs with trapping.
- **Emulated GPU paths:** the CPU build also makes `gempic_rz_gpuemu` (ctest `regression_gpu_emulation`). It runs the GPU code paths on CPU threads: teams of 8 threads with real barriers, atomic deposition, and unordered appends to the particle lists. It agrees with `serial` to 1e-9 on the regression deck and passes all physics tests.
- **Ionization:** the `openmp` and emulated runs give identical results, so the counter-based random numbers do not depend on the thread schedule.
- **Real GPU:** run `ctest` in the GPU build. `regression_cuda` compares the GPU run with the serial reference (1e-6 relative); `physics_cuda` runs the bunch-field, ion-collapse and ionization benchmarks on the GPU. First run on a real GPU (RTX 5090, 2026-10-25): all GPU tests pass, GPU = serial to all printed digits; numbers and timings in `benchmarks/gpu/README.md`.

**Performance notes:**

- **Where the time goes:** the march is sequential in ζ, so the GPU gains from the particles within a slice. A slice with a few thousand particles, as in the examples, is launch-latency bound (about 10 kernel launches per slice).
- **Profiling:** `GEMPIC_PROFILE=1` prints the time per phase; in MPI runs also the host side of the pipelined step and the time per step after the pipeline has filled (`docs/gpu.md`).
- **Several GPUs (MPI):** level s⁰ and its currents stay on the GPU between the steps (only the ghost slices from the rank behind are uploaded), and the per-step diagnostics run on a host thread during the next march.
- **OpenMP:** it scales with the threads (1.8× on 2 cores for the regression deck). Each thread deposits into a private copy of the current half-cell, so no atomics are needed there.

## HDF5 output

`output { format = hdf5 }` (or `both`) writes one file `data_NNNNN.h5` per
output step. Each file holds:

- every azimuthal mode of E and B on the native staggered grid;
- the radial and ζ coordinates;
- the electron and ion densities;
- the beam list: bunches and trapped particles, with species ids;
- the input deck.

All data are in code units, with a `unitSI` attribute on every dataset. The
layout is listed in `docs/input_deck.md`.

- **Size:** `hdf5_precision = single` and `hdf5_compression = 1..9` reduce the size (26.5 MB → 7.6 MB for the regression deck with single precision and level 6).
- **Build:** HDF5 is optional: CMake and the Makefile enable it when the HDF5 C library is found. Without it, `format = hdf5` is rejected when the deck is read.
- **Reading, C++:** `tools/h5_extract.cpp` is an example reader. It prints `info`, `axis`, `map`, `beam`, a `lineout` at any (r, φ), the field `energy` of the window (optionally of a ζ range, per mode group) together with its ζ-Nyquist part (a monitor of numerical Cherenkov radiation), or the `spectrum` dW/dk of the radiation (modes m ≥ 1). It reconstructs the fields from the modes exactly as the particle gather does, including the axis.
- **Reading, Python:** h5py reads the complex fields directly, e.g. `h5py.File('data_00050.h5')['fields/Ez'][1]` for mode 1.
- **Test:** `hdf5_output` checks that the files, read back with `h5_extract`, reproduce the text output value by value (1200 axis values, 60 000 map values, 20 000 beam particles).

## openPMD output

`output { format = openpmd }` (combinable: `format = text, openpmd`) writes files that follow the openPMD standard
1.1.0, `<dir>/openpmd/openpmd_<step>.h5`, readable with openPMD-viewer, openPMD-api, VisualPIC or ParaView. The fields
are written in `thetaMode` on a uniform r–ζ grid (`openpmd_dr`, `openpmd_dzeta`; interpolated as in the particle
gather), and each bunch, the trapped electrons and the electrons from ionization of every ion block are particle
species with SI units, written in every file (empty ones as zero-length records, so openpmd-viewer sees the same
species in all iterations). The files pass the openPMD validator without errors or warnings, and openpmd-viewer
reads every iteration (ctest `openpmd_viewer`); details in [`docs/input_deck.md`](docs/input_deck.md#openpmd-files).

**z = const snapshots.** An output step of GEM-PIC-RZ is the plane z = s: slice ζ of the window crossed it at
t = (s − ζ)/c. The files say so with the iteration attributes `snapshotType = "position"`, `snapshotAxis`,
`snapshotPosition` and `snapshotAxisVelocity`, and every particle carries its crossing time in the record `time`
(as in the openPMD BeamPhysics extension). For existing readers the longitudinal axis keeps the label z = ζ + s
and `time` = s/c. This is our proposal for openPMD 2.0, [`docs/openpmd_zplane.md`](docs/openpmd_zplane.md).

openPMD 1.1 has no non-uniform grids. On request the files also hold the exact data on the code's own nodes
(`output.openpmd_grid = both` or `native`; default `uniform`, because openpmd-viewer fails on them): records `native_*` whose
node positions are data sets referenced by the mesh attribute `gridCoordinates`. This is the form we propose for
openPMD 2.0 ([`docs/openpmd_rectilinear.md`](docs/openpmd_rectilinear.md)); QUARZ writes an interim variant.
`h5_extract` and `tools/openpmd_rectilinear.py` read both; the Python reader also reads VLPL-RZ files, whose stretched radial grid is
only in the mesh attribute `rippic_r_nodes` (`gridSpacing` = the smallest dr). Never take radii from `gridSpacing` alone.

## Checkpoints and restart

`output { checkpoint_every = 100 }` writes `checkpoint_NNNNN.h5` every 100
steps and at the end of the run; `checkpoint_keep` (default 2) limits how many
are kept. `walltime_hours = 23.5` stops a cluster job with a checkpoint before
its time limit (exit code 3).

`gempic_rz run.deck --restart latest` (or `--restart <file>`) continues the
run. The continuation is exact: the checkpoint holds the complete state in
double precision, including the random-generator state. The deck may change
`z_end`, `dz` (or the z table), the output settings and the backend, so a GPU
run can be continued on a CPU. The r and ζ grids must stay the same, and the
restart checks them. See
`docs/input_deck.md`.

- **Tests:** `restart_serial` and `restart_openmp` (`restart_cuda` in a GPU build) compare an interrupted and restarted run with the uninterrupted one. They cover a restart from a checkpoint file and a stop at the wall-time limit followed by `--restart latest`.
- **Hard case:** the ionization-injection example at a0 = 2.5 was also restarted at step 10, after which 4256 more particles are re-streamed. All tables, 6915 beam particles and the HDF5 files at step 14 are identical to the uninterrupted run.

## Memory and output volume

The memory of a run does not grow with the number of steps. It is set by the window and the particles: about
0.25 MB per ζ-slice for 153 radial cells and m ≤ 1, plus about 0.1 kB per macroparticle. The output files can be
much larger than that, and they grow with every output step:

- **Volume report:** the first output step measures how many bytes it wrote. The console then shows the projection for
  the whole run and the free space of `output.dir`:
  `output volume: 0.404 GB per output step in 'run_mb', 106 more output steps: 42.8 GB until z_end (free there: …)`.
  A warning follows if the projection exceeds the free space, or if `output.dir` is on tmpfs (in RAM).
- **Peak memory:** the last console line gives the peak resident memory of the process (`peak memory: 2.4 GB
  resident`; with MPI that of rank 0).
- **Files that fill the memory:** on tmpfs, `/dev/shm`, or in a container whose memory limit counts the file cache, the
  output files take RAM. Example: the DWA microbuncher deck (`examples/dwa_proton_microbuncher`, 1 m lining, 30 mm
  window, 7500 slices) with `every = 5`, `particles = true` and `format = text, openpmd` writes 0.40 GB per output
  step, 41 GB by z = 1.02 m. On a 46 GB virtual machine this filled the memory, while the 16 MPI ranks together needed
  a constant 4.4 GB.
- **Fewer bytes:** a larger `every`; `particles = false` except at a few steps; one format only; `hdf5_precision =
  single` and `hdf5_compression = 6` (about 3.5× smaller); `openpmd_grid = native` instead of the default `uniform` (smaller on
  stretched grids, but openpmd-viewer cannot read it). `bunches.txt` has the beam moments of every step anyway.
- **Test:** `output_volume` (serial and parallel backend) compares the reported volume with the bytes of the files
  written (within 1 %, it agrees to 0.4 %). It checks that the peak memory after 160 steps equals that after 20
  (within 5 % + 20 MB; measured: the same to 1 MB after 20, 80 and 320 steps, serial and OpenMP) and that an output
  directory on `/dev/shm` is reported.

## Free-hand grids (r, ζ, z)

All three axes take their step from reference points, with linear
interpolation in between and a constant step outside, the same principle as
in QUARZ:

```
radial_grid  = table                     # radial step dr(r)
r_points     = 0,  1.5, 4,   24 um
dr_points    = 40, 40,  400, 400 nm
zeta_grid    = table                     # slice spacing dzeta(zeta), zeta = 0 at the rear
zeta_points  = 0,   8,   12,    20,    22.5, 25,    38.2 um
dzeta_points = 127, 127, 31.83, 31.83, 63.7, 31.83, 31.83 nm
z_grid       = table                     # step dz(z) along the propagation
z_points     = 0,   51,  150 um
dz_points    = 2.5, 2.5, 10.2 um
```

- **Mapping:** one mapping (`src/mapping.*`) for all axes. The node positions follow from dx/dk = h(x), with k the
  cell or step index. Within a segment the steps grow geometrically, and the nodes are analytic.
  The summary prints the number of cells and steps, the step range and the largest change from one cell (or step)
  to the next. A warning is issued above 25 %; keep it below ~20 %. Uniform grids (`dr`, `dzeta`, `dz`) remain the
  default and run bit for bit as before.
- **ζ:** the two-slice equations of the scheme (L, B_z, E_z) are trapezoidal rules over one half-cell and hold for
  any half-cell length h_n. The equation of R lives on the slice; its current is the linear interpolation of the
  two neighbouring half-cells, `(h_n j_{n−1/2} + h_{n−1} j_{n+1/2})/(h_{n−1} + h_n)`, i.e. the plain average on a
  uniform grid. The tridiagonal matrices `16 − h_n(2Δ + h_n) Lap` are factorized once per distinct h_n.
  Deposition divides by the local h_n, and beam particles deposit linearly between half-cell centres.
  The beam filter acts in index space, so it removes the odd–even (Nyquist) mode at any local step.
  The window is set by `window_length` (rounded up to a whole cell) or `nzeta`. Laser pulses need about 20 points
  per wavelength over their full length; a warning is issued if the step at a pulse is too large.
- **z:** the step from s is `X(ξ(s) + 1) − s`. Every step refactorizes the (cheap) tridiagonal matrices when Δ
  changes. A restart may continue with a different `dz` or `z_grid`; the ζ grid must be the one of the checkpoint.

**Checks:**
- Constant-step tables reproduce the uniform run exactly (`tests/flexgrid.sh`).
- On a non-uniform ζ and z grid, the OpenMP, GPU-emulation and MPI results equal the serial code to rounding.
- Restarts are exact, also when the z grid changes at the restart.
- The bunch self-field on a ζ grid with steps of 2.5–8 k0⁻¹ across the bunch satisfies Gauss's law to 0.2%,
  which is the shot-noise level (physics test).

| ζ grid: beam-driven wake, n = 0.002 n_c (σ_z = 1.5 k0⁻¹ driver, witness 130 k0⁻¹ behind) | slices | Ez error at the driver / witness | witness ΔE error | witness dE/E |
|---|---|---|---|---|
| uniform, h = 0.25 k0⁻¹ (reference) | 2800 | — | — | 1.932 × 10⁻⁵ |
| uniform, h = 2 k0⁻¹ | 350 | 16% / 6.6% | 1.3% | 1.267 × 10⁻⁵ |
| free-hand: 0.25 at the driver and witness, 2 elsewhere | 734 | 0.11% / 0.84% | 0.06% | 1.933 × 10⁻⁵ |

The E_z errors are relative to the largest |E_z|; ΔE is the energy change of the witness over 50 steps. The free-hand run is 3.6 times faster than the fine uniform run.

| LWFA, `examples/lwfa_witness.deck` to z = 0.2 mm | slices × steps | witness energy at 0.2 mm | run time (2 cores, OpenMP) |
|---|---|---|---|
| uniform ζ (31.8 nm), dz = 5.09 µm | 1200 × 40 | 529.854 MeV | 54 s |
| free-hand ζ (31.8–127 nm, as in `examples/lwfa_flexgrid.deck`) | 897 × 40 | 529.853 MeV | 42 s |
| uniform, dz = 2.5 µm | 1200 × 80 | 530.133 MeV | 142 s |
| free-hand z: 2.5 µm in the up-ramp → 10.2 µm | 1200 × 44 | 530.215 MeV | 68 s |

- **Free-hand ζ grid:** ahead of the back of the bubble, the fields agree with the uniform run to 10⁻⁴–10⁻³ of
  their maximum, also where the step is doubled. Behind it, the sheath crossing is chaotic; the differences there
  are the same as those between two uniform runs with different random seeds.
- **Free-hand z grid:** the energy gain is set mainly by the steps in the up-ramp. With 44 steps, the free-hand
  z grid gives an energy gain within 0.4% of the 80-step run. Uniform 5.09 µm steps are 1.4% off.

## Undulators (FEL)

`undulator` blocks add static planar or helical undulator fields that act on the particles (`src/external.hpp`,
`docs/input_deck.md`). No other change to the scheme is needed. GT2 keeps the full carrier in ζ and is paraxial in
s, so a forward wave stays at fixed ζ, and an electron slips back by λ_r = λ_u(1 + K²/2)/(2γ²) per period. The
transverse current j_⊥ = −e n v_⊥ drives R, and the radiation acts back on the particles through the gather. So
spontaneous and coherent emission, and the FEL interaction, are contained in the existing equations. The ζ grid
resolves the radiation (λ_r/20 or finer). The steps along z resolve the wiggling (λ_u/16 or finer); the summary
warns otherwise. With undulators the beam is pushed in the mean of the fields of the two levels of a step
(`numerics.beam_field = mean`, "Corrections", item 9); this keeps intense beams in planar undulators stable at λ_u/16.

**Radial grid and harmonic cones.** At the frequency hω₁ the harmonic n = h + 1 is emitted off axis, on the cone
θ² = (1/h)(1 + K²/2)/γ² (helical: 1 + K²), with the transverse wavenumber k_⊥ = h k_r θ (k_⊥² = 2h k_r k_u). The
discrete radial operator carries only k_⊥ ≤ 2/dr: a coarser cell throws the wave back, and where the grid stretches
with k_⊥ dr > 1 the numerical dispersion turns grazing waves back (numerical total internal reflection). The turned
cone then collects near the beam. Example: in `benchmarks/harmonics/fel.deck` the 2nd harmonic (h = 2) has
k_⊥ = 1.22 µm⁻¹ (a 5.1 µm radial structure near the beam); the grid (dr = 1 µm to 40 µm, then stretching) turns it
back at 40–52 µm. `--check` warns for every harmonic up to
`output.fel_harmonics` whose cone the grid turns back before the cone leaves the run (θ times the undulator length plus
3σ, at most r_absorber). Keep k_⊥ dr ≲ 1 wherever the cone propagates; stretch only behind the absorber.

**Test: coherent spontaneous emission** (`examples/undulator_emission.deck`). The setup:
- planar undulator, 50 periods of 14.22 mm, K = 0.5;
- bunch of 1 fC at γ = 100, σ_z = 0.1 µm, σ_r = 100 µm, zero emittance;
- λ_r = 0.8 µm, resolved by 32 slices.

The reference is a far-field radiation integral (Jackson 14.65, `tools/undulator_radint.py`) over the same trajectory (with the ramps), times the
bunch form factor exp(−k²σ_z² − k²θ²σ_r²), integrated over 0.6 < k/k_r < 1.3 and θ < 8 mrad.

| quantity | code | radiation integral |
|---|---|---|
| radiated energy (modes m ≥ 1 ahead of the bunch), code units | 5.79 × 10⁻⁸ (dζ = λ_r/32), 5.86 × 10⁻⁸ (λ_r/64) | 6.00 × 10⁻⁸ (1.77 × 10⁻¹⁴ J) |
| peak of the angle-integrated spectrum, k/k_0 | 0.9922 | 0.9920 |
| FWHM of the spectrum, k/k_0 | 0.9775 … 1.0029 | 0.9780 … 1.0030 |
| on-axis wavelength (FFT of E_x) | 0.7995 µm | 0.8 µm |
| radiation pulse | 50 cycles over 5 … 45 µm, the slippage | N_u λ_r = 40 µm |

- **Convergence:** the energy converges with dζ at second order, to −2% of the integral. Halving dz, or refining the
  radial grid threefold, changes it by less than 0.2%.
- **Energy balance:** the additional kinetic-energy loss of the bunch in the undulator (K = 0.5 minus K = 0) is
  5.68 × 10⁻⁸, against 5.79 × 10⁻⁸ radiated.
- **Spectral density:** `h5_extract spectrum` agrees with the integral in absolute value to 2–5% across the line.
- **Backends:** serial, OpenMP, the emulated GPU and 2 MPI ranks give the same results.
- **Helical undulator:** the on-axis polarization is circular (equal |E_x|, |E_y|). The energy is about twice the
  planar value, and λ_r = λ_u(1 + K²)/(2γ²).
- **ctest `undulator`:** 10 periods, 15 s. It checks the energy (±5%), the spectral peak (±0.3%) and the slippage of
  the bunch (8.262 µm vs 8.260 µm from the trajectory).

**Test: high-gain FEL (SASE)** (`examples/fel_sase.deck`, 7.7 min on 2 cores). The setup:
- helical undulator, period 1 cm, K = 1, 60 periods;
- bunch at γ = 1000, 4 kA, σ_r = 10 µm, zero emittance, flat-top over 1.3 µm = 130 λ_r;
- λ_r = 10 nm, resolved by 16 slices;
- radial boundary at 1.5 mm, just beyond γL = 1.3 mm.

The FEL parameter is ρ = 0.009. The 1D power gain length is 5.1 periods, and Ming Xie's formula gives 6.4
(diffraction η_d = 0.40). 2πL_c = 55 λ_r. The amplification starts from the macroparticle noise. A copy with
1000 times less charge has no gain and serves as the reference.

| z (m) | 0.20 | 0.28 | 0.36 | 0.44 | 0.52 | 0.60 |
|---|---|---|---|---|---|---|
| radiated energy / Q², relative to the low-charge copy | 0.95 | 0.93 | 1.00 | 1.22 | 1.76 | 3.77 |

- **Gain length:** the energy above the spontaneous emission (ratio − 1) grows by 3.5–3.6 per 8 periods from
  z = 0.44 m on: a power gain length of 6.3 periods, as Ming Xie's 6.4 (with corrections 7 and 8; before them,
  the ratio reached 3.2 instead of 3.77).
- **After that:** the growth slows down. The bunch is only 2.4 × 2πL_c long, and the energy spread from its
  longitudinal space charge reaches 0.33 ρ.
- **Beam size:** the beam grows from 10 to 12.2 µm by space charge, as the envelope equation predicts.
- **Two corrections were needed** for this test (see "Corrections", items 5 and 6): bunch self-fields for v < c,
  and the Vay pusher. Before them, the beam blew up from 10 to 30 µm and there was no gain.
- **Short bunches:** a bunch of 10 λ_r (≪ 2πL_c) shows no exponential gain. The radiation slips out after
  about 2 gain lengths. The bunching peaks at 0.047, and the radiated energy is at most 3 times the
  coherent emission.

**Limitations:**
- **Helical field:** it is the on-axis field, without natural focusing. External focusing comes from the
  transport elements (quadrupoles, solenoids, plasma lenses), which may overlap the undulator.
- **Shot noise:** in this example the noise comes from the macroparticles. `bunch.shot_noise = fawley` gives
  the true shot noise of the electron number (beamlets); `shot_noise = quiet` gives the same beamlets without
  noise (quiet start, for seeded amplifiers compared with codes that load a quiet beam).

## Mobile ions

`ion` blocks make ion species of the plasma mobile (element or mass, charge state,
share of the neutralizing charge). Ions are loaded at the positions of the plasma
electrons (neutral pairs) and pushed through the window like them, with
q/m = Z/M. The rest of the positive charge stays an immobile background. The
mobile-ion density is written as the column `Zni/n0` of the axis and map files;
the console shows its on-axis maximum. See `docs/input_deck.md`.

## Field ionization

`ion { element = N; charge_state = 5; ionization = adk; density = 3.5e16 cm^-3 }`
makes a species field-ionizable.

- **Rate:** the ADK tunnel rate of every level, evaluated with the instantaneous |E| at the ion (the laser carrier is resolved).
- **Energies:** ionization energies of all charge states of H, D, He, Li, Be, B, C, N, O, F, Ne, Na, Mg, Al, Si, Ar, Cu, Kr, Ag, Xe and Au, taken from the NIST Atomic Spectra Database (ver. 5.12, retrieved 2026-09-27). Provenance and NIST uncertainty flags are in `src/atomic_data.cpp`. `ionization_potentials` can replace them.
- **Algorithm:** a Monte Carlo per macroparticle, with sequential ionization of several levels within one step. The random numbers are counter-based (`src/rng.hpp`): a hash of (seed, particle, step, slice, pass). All backends therefore draw the same numbers, independent of the thread schedule. The rate is averaged over the two slices of each step. The rate of the averaged field would underestimate strongly nonlinear ionization, by 6% for H near threshold at 25 points per wavelength.
- **Freed electrons:** created at rest relative to the ion and tagged by their parent species. Ionization-injected electrons appear as `inj_<name>` in `bunches.txt`.
- **Charge-state output:** `ionization.txt` gives the charge-state distribution of the ions leaving the window.
- **Neutral gas:** `plasma.free_electrons = false` starts from a neutral gas.

## Analytic laser pulses (`analytic_laser`)

Short laser pulses in any direction, e.g. across the window (side injection of a UV pulse for ionization
injection), can be given as `analytic_laser` blocks: paraxial Gaussian pulses evaluated analytically at the 3D
position and lab time t = z − ζ of every particle (`src/analytic_laser.hpp`, docs/input_deck.md). They act on the
push of the streaming particles and of the beam list and on the field ionization of `ion` blocks (field = grid field
+ pulses), but never on the grid: no deposit, no propagation, no plasma response. That is right for pulses that
cross a dilute region or the empty bubble over a few micrometres unchanged, and it costs nothing where no pulse is.

- **Field:** defined by the vector potential (Gaussian envelope, wavefront curvature, Gouy phase, longitudinal
  fields to first order in 1/(k w0)), so ∫E dt = 0 at every point and an electron born at rest at t_b drifts
  with u = −a(t_b) + k^ a(t_b)²/2 after the pulse.
- **Sub-steps:** the carrier need not be resolved by the grid. Where a pulse can reach a particle in a step, the
  push (streaming half-cell or beam sub-step) and the ionization along the path are cut into `steps_per_period`
  (default 32) sub-steps per Doppler-shifted period. The ionization is sampled with the integrated ADK rate over
  the sub-steps: an electron is born at the time of the event (at its phase of the carrier) and pushed in the grid
  field and the pulses to the end of the half-cell. Elsewhere the code is unchanged (bit-identical without the
  block).
- **Checks** (`tests/analytic_laser.sh`, `tests/test_analytic.cpp`, ctest `analytic_laser_*`):
  - *Field.* A pulse along z against the paraxial Gaussian beam of the grid `laser`, written independently: rms
    difference 1.67·10⁻² before, at and behind the focus, which is exactly the envelope term 1/(kL) of the
    vector-potential definition (10× longer pulse: 3.8·10⁻⁴). Vacuum Maxwell equations by finite differences for an
    oblique pulse: residual/(k E0) = 4.6·10⁻³ at w0 = 2λ and 1.15·10⁻³ at w0 = 4λ, falling as (k w0)⁻² (ratio
    3.98).
  - *Grid laser propagated by the field solver* in vacuum through its focus (z_R = 72 k0⁻¹) against the analytic
    pulse: E_x maps differ by 1.3 %, 2.5 % and 2.4 % rms at z − z_f = −100, 0, +100 k0⁻¹ (envelope term 1.3 %).
  - *Drift.* An electron born at rest at 185 birth times across a side pulse, pushed through the march in
    half-cells of 0.25 and 1.4 carrier periods: |u − (−a(t_b) + k^ a(t_b)²/2)| ≤ 4.7·10⁻³ a0.
  - *Beam push through a side pulse* against RK4 with a 100× smaller step: kick error 5·10⁻⁶ a0 (γ = 20) and
    1.2·10⁻⁴ a0 (v_z = 0.77, many carrier periods during the crossing), Boris and Vay alike.
  - *Ionization.* Dilute H, the pulse of `tests/ionization_H.deck` as an analytic pulse along z: ionized fraction
    0.02287 at 25 slices per wavelength and 0.02279 at dζ = 2 k0⁻¹ (3 slices per period: only the sub-steps resolve
    the carrier), grid laser 0.02294, ADK reference 0.02288. A side pulse across the disk (`tests/analytic_side.deck`):
    0.1147 (dζ = 0.25 k0⁻¹) and 0.1142 (dζ = 2.5 k0⁻¹) against the ADK integral 0.1152.
  - *Beam-driven wake* (`tests/analytic_inject.deck`): a He⁺ dopant is ionized only in the steps whose level lies in
    the focal spot of a side pulse (2.6·10⁻² pC there, 0 elsewhere, also with a pulse along −z crossing the driver).
  - OpenMP, the GPU emulation and a real GPU (RTX 5090, `backend = cuda`) reproduce the serial tables; the MPI
    pipeline (`tests/mpi.sh` part 13: 1 rank pipelined identical, 3 ranks and 3 ranks on the device = serial).

## Ionization electrons from short sources (`numerics.trap_gamma_ion`, `ionized_source_weight`)

The slice march counts a streaming macroparticle as the plasma of one level step Δ that every level brings again:
its deposit q dt/Δ over the time dt it spends in a half-cell gives the quasi-static density, which piles up as
1/(1 − v_z) for electrons that move with the wake. For electrons born from a source that is short in z (an
ionizing spot of a side pulse, a thin dopant layer) these copies do not exist: an electron that has advanced D in z
since its birth would have copies from atoms at z − D only. Near trapping (γ ≈ 20, dt ≈ 2γ²h ≈ 160 µm per half-cell
of 0.2 µm, Δ = 0.05 µm at the spot) the default counts the charge of the forming bunch hundreds of times; its field
near the axis heats the bunch transversely and sets its length, in proportion to the dopant density.

- `numerics.trap_gamma_ion = 0`: ionization electrons leave the stream as soon as they advance `trap_advance` steps
  in z (then the beam list, or the stream of the next level for v_z < `vz_beam`), while `trap_gamma` keeps the sheath
  and laser electrons of the plasma streaming. Their trapping is then followed over the real lab distance.
- `numerics.ionized_source_weight = true`: the deposit of an ionization electron born in the current level is
  multiplied by n(z_mid − D)/n(z_mid) of its ion block, the exact quasi-static density for a z-dependent source.
- Both are off by default (bit-identical to earlier versions: all ctests, and the tables of two ionization decks
  compared byte by byte against the previous binary).
- **Check** (`tests/ionized_trapping.sh`, ctest `ionized_trapping_*`; a crossed-pulse spot in a 1 nC bubble): with
  both keys the trapped bunch is the same at dopant densities 10¹⁵ and 10¹³ cm⁻³ (centroid 100.1346 and
  100.1359 µm, rms length 80.6 and 80.5 nm, u⊥ 0.0162 and 0.0163); with the defaults at 10¹⁵ cm⁻³ the bunch sits
  at 97.95 µm with 244 nm and u⊥ = 0.29. Backends and the MPI pipeline (`tests/mpi.sh` part 14) reproduce the serial code.
- Cost: slow electrons stay streaming over several levels; a side-injection run took 2.7× longer near the ionizing
  pulses.

## Heavy trapped macroparticles (`numerics.trap_max_charge`)

A plasma macroparticle carries the charge of its ring cell, q ∝ r dr Δ n / (`ppc_r` · `ppc_phi`). On a stretched or
table radial grid it grows by r dr, by a factor dr_max/dr_min beyond the fine region. When the fine region is
narrower than the bubble, the trapped sheath electrons come from the coarse part: in a laser-wakefield run each of
them carried 50–100 times the charge of the electrons trapped from near the axis, and about ten such point charges
sat on the axis next to the witness bunch. Runs that differ only in rounding (24 or 12 OpenMP threads, the Thomas or
partition solver, CPU or GPU) then part after a few tens of steps: the |E_x| maximum, next to these particles, differs
in the third digit, a little later the trapped charge by whole macroparticles, and the bunches in their wake end with
very different emittances. This is no algorithmic difference between the backends (the serial code and OpenMP agree
until the rounding differences reach a trapping decision); it is the shot noise of a few heavy macroparticles.

The split does not replace radial resolution: with the fine region covering the bubble sheath the trapped charge of
such a case fell about 7 times. Keep the fine region at least out to the bubble radius.

- `numerics.trap_max_charge` (default `auto`, on): a trapped macroparticle heavier than the limit joins the beam list
  as n = ⌈|q|/limit⌉ pieces (at most `trap_split_max`, default 64), each q/n, with the same momentum and ζ, spread
  over its radial cell along its radial direction (r + ((k + ½)/n − ½)·h, h the cell width, at most 2r). Charge,
  momentum, current and the centre of charge stay those of the macroparticle; no piece moves in ζ, so none lands in
  a slice already solved. The pieces then follow their own orbits in the bubble, so the trapped charge is no longer
  carried by a few point charges.
- `auto` = 2π (c/ω_p) `dr_min` Δ n0 / (`ppc_r` · `ppc_phi`), printed in the run summary: a bulk plasma macroparticle
  at r = c/ω_p in a cell of the finest width (on a uniform grid simply the plasma macroparticle at c/ω_p): in the
  case above about 17 pieces per heavy particle. `off`: no split (as before). A wider fine region (dr fine out to
  beyond the bubble radius) removes the cause itself.
- Same on all backends: the split runs in the serial code, the parallel engine (OpenMP, GPU) and both MPI paths; the
  beam list keeps room for the pieces.
- **Check** (`tests/trap_split.sh`, ctest `trap_split_*`, `trap_split_mpi`; a 600 pC driver in 10¹⁸ cm⁻³ on a
  stretched grid, `trap_gamma = 0`): (1) a limit of 10⁹ pC gives output identical to `off`; (2) against the unsplit
  run as the reference, at the first trapping step (identical history) every trapped particle has its group of
  ⌈|q|/limit⌉ pieces with the same total charge and centre of charge (x, y, r) and the same momentum; at step 8 all
  268 groups (1480 pieces, 237 at `trap_split_max`) have equal charges, lie on one ray and within one cell;
  (3) OpenMP and the GPU emulation equal the serial run (difference 0 in `bunches.txt` and the axis fields);
  (4) the MPI pipeline: 1 rank pipelined identical, 3 ranks and 3 ranks on the device = serial; (5) the `auto` limit
  of the summary equals the independent value (0.06687 pC) and the trapped electrons of that deck, all lighter, are
  not split (output identical to `off`).

## Numerical Cherenkov radiation

**Test.** A short ultra-relativistic bunch (1 pC, γ = 1000, σ_r = 2 k0⁻¹,
σ_z = 4 k0⁻¹, i.e. 16 cells) propagates in vacuum for 1000 steps (dz = 20 k0⁻¹,
2.5 mm at 0.8 µm). Without a remedy a field pattern grows behind the bunch. Its
signature is a sign change from slice to slice (kh = π), with E_x = B_y, i.e.
pure R. The field energy at the ζ-Nyquist wavenumber reaches 9% of the total.

**Cause.** The GT2 dispersion relation of a single Fourier mode is

  tan(ωΔ/2) = Δ h k⊥² sin θ / (16 sin²(θ/2) − h² k⊥² cos²(θ/2)),  θ = k_ζ h.

ω = 0 for θ = π and every k⊥. That mode is stationary in the window, like the
bunch, so the bunch's macroparticle noise drives it resonantly. Its group
velocity dζ/ds = −h²k⊥²/8 carries it backwards, slowly. The field does not act
back on the bunch coherently, so this is radiation, not an instability. It
scales with the shot noise (∝ 1/N_macro) and with the propagation distance.
Smaller dz does not help; it is a property of the ζ-discretization.

**Remedy.** `numerics.beam_filter` (default 1) applies a (1,2,1)/4 filter along
ζ to the current of the beam-list particles before the field solve. The
filter's response cos²(θ/2) is zero at θ = π, so the resonant source is gone.
The plasma current is not filtered, so the plasma response and the wake are
unchanged. The filter is the same in the serial code, the OpenMP/GPU engine
and the MPI pipeline: the results are identical up to rounding, also with a
bunch straddling a rank boundary.

**Rear end of the window.** Testing in plasma revealed a second, independent
error. At the last slice (ζ = 0) the current sum of the scheme needs the
half-cell behind the window, which was taken as zero. That halved the source of
R there, and a spike grew at the rear boundary. Now the missing half-cell
equals the last one (zero-gradient closure).

| case (W_nyquist / W_total at the end) | filter 0 | filter 1 |
|---|---|---|
| vacuum, 16-cell bunch, 1000 steps | 8.6 × 10⁻² | 1.3 × 10⁻⁴ |
| plasma wake (0.002 n_c, 0.2 pC driver, 600 slices), 200 → 400 steps | 1.3 → 1.9 × 10⁻², growing | 9 → 8 × 10⁻⁵, constant |
| `tests/cherenkov.sh`: vacuum, 300 steps | 4.3 × 10⁻² | 1.3 × 10⁻⁴ |
| `tests/cherenkov.sh`: plasma, 100 steps | 8.6 × 10⁻³ | 1.3 × 10⁻⁴ |
| `examples/lwfa_witness.deck`, 30 steps | 2.36 × 10⁻⁴ | 2.36 × 10⁻⁴ |

With the filter the ratio sits at the floor of the diagnostic: the estimator
(2F_n − F_{n−1} − F_{n+1})/4 also picks up the smooth field, by (kh)⁴/16. The
Nyquist energy itself drops by a factor of 750 in the vacuum case. In the plasma case the driver and witness parameters agree to 4 digits with and
without the filter, and the wake differs by 0.35%. In the LWFA example the
Nyquist part comes from the laser and the plasma, not from the bunch; the
witness energy changes by 2 × 10⁻⁴ MeV. Use `h5_extract <file> energy` to
monitor W_nyquist in your own runs.

**Limits.** A bunch with structure on the scale of 2–3 cells loses part of it:
one pass damps kh = 0.2 (31 cells per wavelength) by 1%, and kh = π/2 by 50%.
Such a bunch is under-resolved anyway. `beam_filter = 0` reproduces the
earlier versions except in the rearmost slice.

## Long plasma wakes: prediction of the plasma current (`numerics.predictor`)

**Problem.** The R update of slice n (Eq. of the method paper, `Discretization`) needs j¹ of the two
half-cells next to the slice, but the half-cell behind it, n − ½, is pushed only after slice n has been
solved. Up to version 1.0 its current was predicted by that of the old level, j⁰, and R(n) was corrected
afterwards; the fields E_z, B_z, L of slice n and the particles pushed with them kept the error
(Δ/4)(j¹ − j⁰). In a long plasma wake this error drives the plasma at its resonance, and the response adds up
along ζ: a plasma wave at k ≈ 0.9 k_p grew from the noise by a factor per step that rises with the length of
the window (×2 for 20 c/ω_p, ×10 for 60, ×35 for 200, at Δ = 200 c/ω_p; AWAKE self-modulation at 7e14 cm⁻³).
A smaller Δ did not help: within Δh ≤ 4/ω_p² it grew per distance even faster, and at Δ = 2 c/ω_p the mode at
k_ζ = ω_p/2 took over. The same error is the origin of the "fast
spurious modes" behind the bubble that the next section treats by smoothing, and it made the wake after the
first step 28 % too low (5.2 … 5.4 × 10⁻⁶ E0 for Δ = 20 … 200 c/ω_p instead of 7.35 × 10⁻⁶ from the linear theory,
uniform plasma, n_b/n0 = 10⁻⁵, k_p σ_r = k_p σ_z = 1).

**Remedy** (`numerics.predictor = zeta`, the default): j¹ of half-cell n − ½ is predicted by j⁰ there plus
the change j¹ − j⁰ extrapolated linearly along ζ from the half-cells n + ½ (this pass) and n + 3/2 (final),
so the error is (h ∂_ζ)²(j¹ − j⁰) instead of j¹ − j⁰. A steady wake is predicted exactly, as before. The
R correction after the half-cell is final is unchanged. In the MPI pipeline the front rank sends j¹ − j⁰ of
its last half-cell with the prediction it already sends; serial, OpenMP, GPU emulation and MPI (2–4 ranks,
host and engine march) give identical results.

**Passes per slice.** The prediction now depends on half-cell n + ½ of the current pass with the weight 2, so
the passes must converge: windows of many plasma periods need `numerics.iterations = 4` (a warning above 30
periods). Uniform plasma, weak driver, window 1000 c/ω_p (160 periods), h = 1/64 c/ω_p, max |E_z| on the axis
(linear theory 7.35 × 10⁻⁶ E0, noise included):

| Δ [c/ω_p] | 2 passes | 3 passes | 4 passes | 6 passes |
|---|---|---|---|---|
| 200 (16 steps) | grows ×8 per step, 2 E0 at step 9 | rises to 2.8 × 10⁻⁴, back to 8.5 × 10⁻⁶ | 8.1 … 8.3 × 10⁻⁶, flat | 8.0 … 8.3 × 10⁻⁶ |
| 50 (40 steps) | grows ×1.8 per step | 8.2 … 8.4 × 10⁻⁶ | 8.2 … 8.3 × 10⁻⁶ | 8.1 … 8.3 × 10⁻⁶ |
| 20 (60–80 steps) | grows ×1.4 per 5 steps | 8.2 … 8.3 × 10⁻⁶ | 8.2 … 8.4 × 10⁻⁶ | 8.2 … 8.4 × 10⁻⁶ |

With up to ~20 periods (laser wakefield windows) 2 passes are enough.

**One pass is not enough with plasma.** `numerics.iterations = 1` uses the predicted currents without
correction, and the laser then gains energy from step to step. Flying-focus LWFA in neutral He (LASY
axiparabola-type pulse, 5 × 10¹⁷ cm⁻³ after full ionization, Δ = 5 µm, h = 0.04 µm, 10 mm; reported by a user
against FBPIC), laser field energy at z = 0 → 10 mm:

| passes | smoothing a | He | energy [J] |
|---|---|---|---|
| 1 | 0 | neutral, ADK | 0.854 → 1.006 (+18 %) |
| 2 | 0 | neutral, ADK | 0.854 → 0.841 |
| 2 | 0.25 µm | neutral, ADK | 0.854 → 0.841 |
| 2 | 0.25 µm | pre-ionized | 0.854 → 0.845 |
| FBPIC | | neutral, ADK | 0.855 → 0.842 |

In vacuum 1 and 2 passes keep the energy constant (0.8541 J over 2 mm), so the growth is the uncorrected
coupling to the plasma, not the field solve. The code warns about `iterations = 1` with plasma.

**Checks.**
- `tests/long_wake.sh` (window 60 c/ω_p, Δ = 100 c/ω_p, 8 steps): the k_p amplitude of E_z on the axis is
  3.661 × 10⁻⁷ m c ω0/e against 3.677 × 10⁻⁷ from the linear theory (Keinigs & Jones), flat from step 6 to 8;
  with `predictor = level` it is 14 000 times larger.
- LWFA against FBPIC (`benchmarks/lwfa_fbpic`, cold plasma, no smoothing; rms of E_z − E_z(FBPIC) at 100 µm behind
  the bubble, 2 … 12.5 µm / in the first periods, 14 … 38 µm, in m c ω0/e):

  | Δ | `level` | `zeta` |
  |---|---|---|
  | 2.5 µm | 0.0018 / 0.0004 | 0.0005 / 0.0005 |
  | 1.25 µm | 0.0098 / 0.0005 | 0.0022 / 0.0005 |
  | 5 µm | 0.0531 / 0.0048 (spikes ±0.5) | 0.0008 / 0.0004 |
  | 5 µm, smoothing a = 2 k0⁻¹ | 0.0079 / 0.0009 | 0.0008 / 0.0005 |

  The rest at Δ = 1.25 µm is the noise of electrons switching levels (`trap_advance`, next section).
- Dense plasma (0.01 n_c, `benchmarks/laser_evolution`), cold, without smoothing, at 100 / 300 µm: laser energy
  W/W0 0.962 / 0.726 (FBPIC 0.967 / 0.731), peak |E_x| 0.797 / 0.373 (FBPIC 0.780 / 0.331); with `level` the
  peak |E_x| was 1.884 / 0.913. The same with 4 passes and with Δ = 1 µm.
- `tests/regression.deck` (laser wake, 2 plasma periods, a density ramp): the laser changes by < 0.2 %, the wake
  ahead of the bubble back by 1 … 2 %; behind it the axis caustic changes (density spike 124 → 50 n0). The
  reference in `tests/reference` was regenerated.

`numerics.predictor = level` restores the old prediction.

## Bubble closure: regularization (`plasma.smooth_length`)

**Problem.** Behind the first bubble of a laser wake the on-axis E_z can show oscillations on the scale of the
laser wavelength that FBPIC does not have (`benchmarks/lwfa_fbpic`, ζ < 13 µm at 100 µm). They come from the back
of the bubble, where the electrons that close it converge on the axis: for a cold plasma and a perfectly
axisymmetric driver this is a caustic, with a density that grows without bound as the cells are refined (124 n0
on the axis in `tests/regression.deck`). Two numerical effects of the scheme act there. (The numbers in this
section are for the old current prediction, `numerics.predictor = level`. The fast spurious modes came mostly from
its error; with the default `zeta` the cold plasma matches FBPIC without smoothing, see "Long plasma wakes".)
- **Fast spurious modes.** The reduced field equations have a resonance at k_ζ = ω_p/2 where ω → ∞ (the
  dispersion relation ω = 2k_ζω_p²/(4k_ζ² − ω_p²)). The trapezoid in s maps such modes onto undamped
  modes that change sign from step to step. With the local ω_p of the density spike they fall on resolved
  scales. With Δ = 5 µm instead of 2.5 µm, they grow at the bubble back: E_z reaches ±0.5 instead of 0.04, and
  the axis density alternates between 30 and 1800 n0 from step to step.
- **Switching levels.** Sheath and laser-driven electrons move forward by more than Δ while they cross the
  window. When their z reaches the next level they are taken out of the current level and continue in the next
  one from the same ζ; every such switch is a small jump in the current. Their number grows as Δ decreases,
  and so does the noise: with Δ = 1.25 µm the rms deviation from FBPIC behind the bubble is 5 times larger than
  with 2.5 µm (0.0098 vs 0.0018 m c ω0/e).

**Remedy**, as in QUARZ: the sources of the streaming plasma (electrons, ions, freed electrons) are smoothed
radially after the deposit of every half-cell,

    j⊥ ← (1 − a² ∇²_vec)⁻¹ j⊥,     (ρ, j_z) ← (1 − a² ∇²_m)⁻¹ (ρ, j_z),

per azimuthal mode. Every ring of charge gets a finite width a, which caps the spike. ∇²_vec = grad div − rot curl
is built from the operators of the field solver on the staggered grid. div ∇²_vec = ∇²_m div then holds exactly, so
the filter commutes with the divergence and the smoothed currents conserve the smoothed charge (unit test in
`test_deck`). The vector system is pentadiagonal (j_r and j_φ interleaved), the scalar one tridiagonal. Both are
factorized once, so the filter costs less than 1 % of the run time. The beam list and the fields acting on the
particles are not smoothed. MPI, OpenMP and the GPU engine give the same results as the serial code.

| LWFA vs FBPIC at 100 µm (`benchmarks/lwfa_fbpic`), rms of E_z − E_z(FBPIC) [m c ω0/e] | Δ = 2.5 µm | Δ = 1.25 µm | Δ = 5 µm |
|---|---|---|---|
| behind the bubble (2 … 12.5 µm), cold plasma | 0.0018 | 0.0098 | 0.053 (spike ±0.5) |
| behind the bubble, a = 1 k0⁻¹ | 0.0010 | 0.0017 | 0.030 |
| behind the bubble, a = 2 k0⁻¹ (0.25 µm, 0.09 c/ω_p) | **0.0007** | **0.0007** | 0.0079 (stable) |
| first wake period (14 … 38 µm), cold / a = 2 k0⁻¹ | 0.0004 / 0.0005 | 0.0005 / 0.0005 | |

- **Convergence:** with a = 2 k0⁻¹ the wake behind the bubble is the same for Δ = 2.5 and 1.25 µm, and matches
  FBPIC.
- **Cost of the model change:** the smoothing shifts the bubble back by about a. The first period changes by
  0.0001 rms (1.6 % → 1.9 % rms of the peak against FBPIC), and the peak E_z at the back changes from 0.047
  (spike) to 0.040 (FBPIC 0.042).
- **Choice of a:** at least the axis cell and the slice spacing. Off by default.
- **Dense plasmas** (0.01 n_c, `benchmarks/laser_evolution`): the fast modes also grow in the nonlinear wake several
  periods behind the laser, with E_z up to 20 times the FBPIC value. They need a ≈ 0.3 c/ω_p for the wake (mode
  m = 0), while the laser-driven currents (m = 1) need only ≈ 0.1 c/ω_p and are changed by more:
  `plasma.smooth_length_m0` sets a for m = 0 separately (here 3 and 1 k0⁻¹).

**Other switches** (both off by default, kept for studies):
- `numerics.trap_advance = k`: an electron leaves its level only after advancing k steps. With k = 4 to 8
  (5 … 10 µm) the noise from switching levels disappears at Δ = 2.5 and 1.25 µm (rms 0.0015 … 0.0017).
- `numerics.trap_gamma = g`: a particle that advances beyond its level is moved to the beam list (trapped) only if
  its γ ≥ g. Electrons in a laser of a0 = 3 quiver with γ ≈ 1 + a0²/2 and v_z ≈ 0.9 c; they advance far beyond Δ
  while crossing the pulse without being trapped, and with g = 0 (default) are counted as trapped. Choose g for the
  largest |a| of the run, not for the initial a0 (next section).
- `numerics.theta > 0.5`: an off-centred update of R in s that damps the fast spurious modes by (1 − θ)/θ per
  step. θ = 0.6 gives rms 0.0003 for Δ = 1.25, 2.5 and 5 µm. It is first order in Δ for any oscillating source,
  so it must not be used with undulators.

## Electrons that quiver across `trap_gamma`

**Rule: `numerics.trap_gamma` must lie well above 1 + a²/2 for the largest |a| that the pulse reaches anywhere in the
run.** Self-steepening and self-focusing can raise |a| well above the initial a0. If the threshold lies inside the quiver
motion, plasma electrons go to the beam list and back to the stream when they are slower than `vz_min`, without being
trapped, and the fields get a spurious short-wavelength part.

**Example** (`tests/trap_return.deck` with a wider pulse, waist 20 k0⁻¹ and `r_max` 60 k0⁻¹: steep front, |a| = 7,
n = 0.01 n_c, Δ = 8 k0⁻¹, cell 0.05 k0⁻¹; rms share of the on-axis E_x above 2.5 k0):

| run | after 48 k0⁻¹ | after 96 k0⁻¹ |
|---|---|---|
| `trap_gamma = 1000` (no hand-over) | 0.16 % | 0.13 % |
| `trap_gamma = 20` | 2.8 % | 3.1 % |
| 20, Δ = 4, 2, 1 k0⁻¹ | 1.6, 0.65, 0.35 % | |
| 20, half the ζ cell | 3.4 % | |
| 20, beam push in sub-steps of 0.5 k0⁻¹ | | 3.5 % |

**Cause:** the current of the two lists does not join. A streaming electron deposits its current along its path in ζ.
On the beam list it is deposited as a point, once per level. That is right for a trapped electron, which stays at its ζ,
but an electron quivering with γ − u_z ≈ 1 slips by (1 − v_z)Δ/v_z per step, here 0.7 k0⁻¹ = 14 cells (median): its
current is a row of points instead of a line. Second, the point at the hand-over level repeats a part of the path that
the stream has already deposited. An experiment with the deposit changed on the beam list (not in the code) shows that
both matter: the share after 96 k0⁻¹ is 3.8 % without the repeated part, 2.2 % with the deposit along the path, and
0.45 % with both. More particles or a finer ζ cell do not help, because electrons of the same phase cross the threshold
together; a more accurate beam push does not help either. A smaller step does, since the slip is proportional to Δ.

**Warning:** when at least 100 plasma electrons have returned from the beam list, and at least 10 % of the number that is
on it, the run prints once `WARNING: … plasma electrons went to the beam list and back …` with the present |E_x|max and
the γ it corresponds to. Repeat such a run with a higher `trap_gamma`. Ionization electrons are not counted: in
`examples/ionization_injection.deck` thousands return, and the short-wavelength E_x is not larger than without any
hand-over (1.3 % against 1.6 %). All returns are counted in the last line of the run. Ctest `trap_return_*`.

## Thin, intense beams: consistent beam sources and per-mode implicitness

A thin, intense, low-γ beam structure (here a ring of radius 0.75 µm and rms width 20 nm, half a radial cell,
10 kA, γ = 50, on matched circular orbits in a plasma lens) needs its radial self-force, which is only 1/γ² = 4 × 10⁻⁴
of E_r, to that accuracy. Three errors of the standard scheme spoil it (numbers from `tests/thin_ring.sh` and the
private development runs):

1. **Static mismatch of j_z.** The discrete Ampère law of the E_z equation relates the mean of div B at the slices
   ζ_n, ζ_{n+1} to j_z of the half-cell between them, while the initial bunch field and every R update attach to a
   slice the mean of the two neighbouring half-cells. The difference, −(h²/4) ∂²_ζ j_z, drives a spurious E_z along
   ζ; at the edges of a flat-top it is O(j_z) for any ζ resolution, and d_r E_z ~ 1/w at a sheet of width w enters
   L = E_r − B_φ. A static ring at γ = 10⁶ (an exact steady state at s = 0) got E_z = 4.5 × 10⁻³ and L = 6 × 10⁻⁴
   of max E_r after one step.
2. **Non-conserving radial current.** j_r (faces) and j_z (centres) were deposited with separate linear weights, so a
   sheet thinner than a cell left a Gauss-law error ("ghost" charge) behind wherever it moved.
3. **Undamped odd-even mode of the stiff E_z constraint.** For a radially moving β → 1 charge, E_z jumps across the
   sheet such that d_r E_z = −j_r cancels j_r in the L equation (the field of each charge is a tilted pancake). At
   large Δ the scheme enforces θ G(E_z¹) + (1 − θ) G(E_z⁰) ≈ −j_r; with θ = 1/2 that is E_z¹ = −2 j_r − E_z⁰, an
   undamped odd-even mode in s excited by every change of j_r, and L sees E_z¹, not the mean.

`numerics.beam_consistent = true` fixes 1 and 2: the half-cell equations (E_z, L_r, L_φ) get the (¼, ½, ¼) mean of the
beam current the R update uses, and the R update gets the charge-conserving radial flux of the step (per particle
the change of its centre weights between the two positions, with the j_φ of the R_φ update for m ≥ 1; with
`beam_field = mean` the flux starts from the first-push positions of the last step, with which R agrees).
`numerics.theta_stiff = 1` fixes 3: θ becomes an operator, θ_k = (θ + μ_k)/(1 + μ_k) with μ_k = c h Δ |λ_k| per
radial eigenmode of E_z and B_z, so θ_k = θ for every mode the step resolves (all radiation: c h Δ |λ| ≪ 1, damping
negligible) and θ_k → 1 (L-stable) for the stiff near-field modes. The implicit matrices become pentadiagonal.
With `beam_consistent`, bunches also start with the co-moving field of their azimuthal current (B_z, E_φ of a
rotating beam; without it a rotating ring gets a large torque in the first step), discretized as the steady state of
the scheme (E_φ from the difference of A_φ across half-cells).

| ring test (0.5 mm, dz = 20 µm) | old scheme | `beam_consistent` + `theta_stiff = 1` | reference |
|---|---|---|---|
| static ring, γ = 10⁶: max L / max E_r after a step | 6 × 10⁻⁴ | 5 × 10⁻¹³ | 0 |
| prescribed expansion v_r = 3 × 10⁻⁴ c: max L / max E_r | 1.7 × 10⁻³ | 2 × 10⁻⁷ … 9 × 10⁻⁶ | O(v_r²) |
| 10 kA ring at rest, no lens: r 1/50/99 % (µm) | 0.69 / 2.49 / 4.48 | 0.74 / 1.37 / 1.95 | 0.73 / 1.44 / 1.98 (shell model) |
| same ring on matched orbits in a lens: u_r rms | 0.32 | 0.0025 | 0.0022 (shell model) |
| angular momentum ⟨r u_φ⟩ (start 0.5365) | 1.27 | 0.535 | 0.537 (shell model) |

The reference is a long-beam shell model (every electron a charged, current-carrying cylindrical shell; Gauss,
Ampère, B_z of the rotating shells, the lens; `tests/thin_ring.py`). With one azimuthal mode only (m_max = 0) the old
breathing instability is gone completely; m = 1 needed the charge-conserving flux with j_φ. Beyond ~0.5 mm the
longitudinal space charge of the sharp-edged flat-top (±10 % in γ per mm at head and tail, physical) mismatches head
and tail to the lens; the shell model, which has no E_z, does not describe that. Both switches are off by default;
`beam_consistent` is not yet available in the MPI pipeline.

## Metal walls: waveguides and beam pipes of variable radius

The block `wall { … }` puts a perfectly conducting lateral wall at r = r_w(z) (constant, a table or a function of z;
`docs/input_deck.md`). It models hollow metal waveguides, metal capillaries and beam pipes, also tapered ones.

**Why it fits the method.** With s = z (GT2) a level is the plane z = s: at every step the whole window lies at one
z, so the wall has one radius for all slices. The wall changes only the radial boundary of the field solver from
step to step; it is not staircased or tilted in ζ.

**Discretization.** The faces 0…K and centres 0…K−1 lie inside, ρ_K ≤ r_w < ρ_{K+1}; the fields outside are zero.
- E_z (centres) has its ghost value at r_w itself (the last cell ends at the wall), so the wall can lie anywhere in a
  cell; the radial Laplacians then have the eigenvalues of the tube: k a = 3.8315 / 7.0129 (TM₁ₙ, exact 3.8317 /
  7.0156) and 1.8411 / 5.3302 (TE₁ₙ, exact 1.8412 / 5.3314) at a = 60 cells.
- B_z (faces) has zero flux through r_w (E_φ = 0): the control volume of face K is [c_{K−1}, r_w].
- **Sloped wall:** on r = r_w(z) the tangential field is E_z + r_w′ E_r, so E_z = −r_w′ E_r at the wall (E_r of face
  K at level s⁰ in the same slice, r_w′ the slope of the step). This carries the radial Poynting flux
  S_r = r_w′ S_z that pushes the field away from a narrowing wall. With E_z = 0 the wall swallowed the field of the
  annulus it cut off at every step: in the test below a third of the energy, the peak 20 % low.
- **Widening wall:** the field at the old wall (E_r, B_φ, B_z of face K, E_z at the wall) continues into the opened
  annulus; E_φ there starts at 0. Zeros there made a jump of the normal field that radiated high TM modes (E_z five
  times too large).
- Particles are lost at r ≥ r_w(s¹); no plasma is loaded inside the metal. The radial absorber is off.

**Test (`tests/wall.sh`, ctest `wall_serial`, `wall_openmp`, `wall_gpu_emulation`).** A Gaussian laser (λ = 0.8 µm,
w0 = 5 µm, a0 = 0.01, vacuum) in a 12 µm tube is a mixture of TE₁ₙ and TM₁ₙ modes, which beat (TE₁₁ collects 3 rad,
TM₁₁ 13 rad over 2 mm; the field changes by 17–32 % rms). The reference `tests/wall.py` decomposes the code's own
initial field into the modes of the tube, for every Fourier component κ in ζ, and evolves them with the dispersion
relation of the scheme (paper, Eq. disp); in a taper every mode keeps its normalized amplitude (adiabatic local
modes). dr = 0.2 µm, dζ = λ/16, dz = 5 µm, 2 mm:

| case | E_x: rms diff / max | E_z: rms diff / max |
|---|---|---|
| straight, a = 12 µm (also 11.95, 12.1, 12.17 µm: inside a cell) | 0.8 % | 1.2 % |
| same, dz = 1 µm | 0.35 % | 0.7 % |
| narrowing, 12 → 9 µm | 1.0 % (peak 5.4514 vs 5.4486 × 10⁻³) | 2.7 % |
| narrowing, 12 → 9 µm, dz = 1 µm | 0.5 % | 1.5 % |
| narrowing, 12 → 7 µm | 1.8 % | 4.8 % |
| widening, 9 → 12 µm (w0 = 3.5 µm) | 1.4 % | 3.7 % |
| *no wall (a 12 µm reference)* | *22 %* | *24 %* |
| *wall at 12.5 µm (a 12 µm reference)* | *23 %* | *27 %* |
| *narrowing with E_z = 0 on the sloped wall* | *4.7 % (peak 20 % low)* | *6 %* |

Against the continuum relation ω = 2κk⊥²/(4κ² − k⊥²) the straight tube agrees to 6.6 % at dζ = λ/16 and 2.4 % at
λ/32: that difference is the ζ discretization of the scheme, the same without a wall. A plasma in the tube has the
deck's density inside and none in the metal. All backends, the pipelined step and MPI on 3 ranks (also the device
march) agree with the serial run to all printed digits (`tests/mpi.sh`), and so does a real GPU (RTX 5090, ctest
`wall_cuda`: the same numbers as above); without a wall block the results are
bit-identical to the code before.

**Limits.** Backward waves are outside the model (∂_s L is dropped): reflections at steps, irises and corrugations
(disk-loaded structures, Bragg reflection) are missing, so the radius must change slowly on the scale of the guided
radiation (|r_w′| ≪ 1, adiabatic tapers). The guided modes must be paraxial, k⊥ = j/r_w ≪ k. Not combined yet: a
varying radius with `numerics.theta_stiff`; the wall with a `flying_focus` block or `laser.inject = boundary` (they
need the absorber). Dielectric linings: section "Dielectric media".

## Dielectric media: dielectric-lined tubes, Cherenkov radiation, lasers in media

The block `dielectric { … }` puts a medium of constant permittivity ε(r, z) into the field equations (layers or a
function of r and z; `docs/input_deck.md`). With a `wall` as the metal jacket it models a dielectric wakefield
accelerator (DWA); an open medium gives Cherenkov radiation; a laser in a gas or glass slips back by its group delay.

**Why it fits the method.** With s = z a level is the plane z = s, so ε is constant along ζ on a level: one radial
profile per step, like the wall radius. The field of a bunch at v ≈ c in a structure is synchronous (phase velocity
c): it is stationary in the window, the march in ζ is causal for it (group velocities < c), and for such fields the
reduced GEM system is exact (∂_s L, which the system drops, vanishes).

**Equations.** The medium enters only as the polarization current J = ∂_t P = −∂_ζ(χE), χ = ε − 1:
∂_s R = … − J_⊥ (the R update), ∂_ζ L = ½(… + J_⊥), and ε ∂_ζ E_z = −(curl B)_z + j_z. B_z is unchanged (Faraday).

**Discretization.**
- J is integrated over every half-cell with the trapezoidal rule, like L and E_z:
  (J_n + J_{n+1})/2 = −χ(E_{n+1} − E_n)/h_n. In the L and E_z equations this is exactly the half-cell current
  −χ(E_{n+1} − E_n)/h; in the R update J_n enters with the s-trapezoid, −Δ[(1 − θ)J⁰_n + θJ¹_n].
- J_n is linear in E_n = (R_n + L_n)/2, so R and L of a node follow from a local 2×2 relation; the half-cell equations
  for B_z and E_z stay linear in (E_z, B_z) of the slice. In vacuum the identities CE(Ge, (im/c)e) = 0,
  CB((im/ρ)b, gb) = 0 decouple them; where χ changes with r, E_z and B_z of the modes m ≥ 1 couple (the physical
  TE–TM mixing of hybrid modes). With (b₀, e₀, b₁, e₁, …) interleaved, the system of every mode is pentadiagonal; its
  matrix is built by probing the same operator that gives the right-hand side (5 columns at a time, checked against
  a random vector), so matrix and right-hand side agree by construction, also at the wall (`src/dielectric.cpp`).
- J of the transverse components is a running value along ζ (zero ahead of the window): J¹ from the slices of the
  march, J⁰ recomputed from the stored slices of s⁰. There is no extra state: checkpoints and restarts are unchanged.
- **Stability:** a von Neumann analysis of the slab analogue (χ = 10⁻⁴ … 9, all h, Δ, k⊥, θ = k_ζh) gives |G| = 1, a
  neutral scheme like the vacuum one. A one-sided ζ-derivative of χE in the R update (slices n, n+1, n+2) is unstable
  (amplified at the half-cell resonance of the L/E_z march), and a centred one would need slice n−1 (a predictor).
- Interfaces: cell average of ε for E_z, E_φ (tangential), harmonic mean for E_r (normal; D_r is continuous).

**Tests (`tests/dielectric.sh`, `tests/dielectric.py`; ctest `dielectric_serial`, `dielectric_openmp`,
`dielectric_gpu_emulation`).**
1. ε = 1 through the dielectric solver reproduces the vacuum solver (laser in a metal tube, map identical).
2. **Dielectric wakefield accelerator** (`tests/dielectric_dwa.deck`): vacuum channel a = 50 µm, ε = 3.8 (quartz)
   up to the copper wall at b = 75 µm, a 100 pC, 10 µm, 5 GeV bunch offset by 10 µm, entering the structure at
   z = 0.1 mm; dr = dζ = 0.5 µm, dz = 20 µm, 1 mm of structure. The reference is the modal theory of the synchronous
   modes: TM₀ₙ (E_z uniform in the channel, J₀/Y₀ in the lining, matched E_z, B_φ), the loss factor
   κ = E₀²/(4u(1 − β_g)) from the stored energy u and the power P (β_g = P/uc), and the on-axis wake
   E_z = Q Σ 2κ_n e^{−k_n²σ²/2} cos k_n(ζ − ζ_b). For the offset (m = 1) the hybrid modes HEM₁ₙ follow from the
   6×6 matching of E_z, B_z, E_φ, B_φ:

   | mode | k theory [1/mm] | code | amplitude theory | code |
   |---|---|---|---|---|
   | TM₀₁ | 32.908 | 33.066 (0.5 %) | 1.2497e-4 | 1.2533e-4 (0.3 %) |
   | TM₀₂ | 94.103 | 94.493 (0.4 %) | 5.446e-5 | 5.354e-5 (1.7 %) |
   | TM₀₃ | 162.53 | 163.98 (0.9 %) | 1.161e-5 | 1.159e-5 (0.2 %) |
   | HEM₁₁ (on-axis E_x) | 28.742 | 28.919 (0.6 %) | | |
   | HEM₁₂ | 48.058 | 48.206 (0.3 %) | | |

   The wavenumber error is that of the radial grid (TM₀₁, a = 50.125 µm inside a cell: 3.5, 2.0, 1.2 × 10⁻³ at
   dr = 0.5, 0.25, 0.125 µm; the fit of 2–3 periods adds ~10⁻³).
   **Energy flow.** The wake behind the bunch fills from the entrance at the group velocity: it ends 1506 µm behind
   the bunch after 1 mm, against s(1/β_g − 1) = 1502 µm with the β_g = 0.3997 of the GEM system (0.3 %). Maxwell's
   β_g is 0.3251 (P/u and the derivative of the exact dispersion relation agree), i.e. 2076 µm: the reduced system
   drops ∂_s L, and in a dense dielectric L = (1 − ε)E_r is not small. The steady wake (wavenumbers, amplitudes) is
   exact; filling transients and the end of the wake are those of the GEM system (TM₀₂: 0.545 vs 0.503, TM₀₃: 0.607 vs
   0.576). Alexander's decision (2026-11-05): keep the GEM model and document this.
3. **Cherenkov cone** (`tests/dielectric_cherenkov.deck`): a 3 µm bunch in an open ε = 2 medium: the |E_z| front lies
   on ζ = ζ_b − r tan θ, tan θ = √(ε − 1) (cos θ = 1/n): slope 1.0081 against 1 (0.8 %).
4. **Laser in a medium** (`tests/dielectric_laser.deck`, ε = 1.1, a wide pulse): it slips back by (n_g − 1) z with
   n_g − 1 = 0.048811, against the scheme's dispersion 0.048803 (closed form for k⊥ → 0: ω(κ) = (2/Δ)
   arctan((Δu/h) tan(κh/2)), u = 2χ/(4 + χ)), the GEM continuum 0.048780 and Maxwell's 0.048809.

All backends agree with the serial run (OpenMP and the device engine in the GPU emulation to rounding); the
pipelined step on one rank and MPI on 2 and 3 ranks are bit-identical to it (the running J crosses the blocks in the
F message, the corrected L of slice b in the R message; `tests/mpi.sh`). Without a `dielectric` block the code paths
are unchanged.

Example: `examples/dwa_proton_microbuncher/` (a 1 mm quartz-lined tube with an external FODO channel, drive beam,
proton microbuncher and klystron; its thin lining fills the wake within 4 % of Maxwell's group velocity).

**Corrugated metal pipes** (a THz source; `tests/corrugated.*`, ctest `corrugated`).

The corrugation itself is outside the model:
- its fields vary along z on the scale of the period p ≪ λ (near-wall Floquet harmonics, standing fields in the
  slots), so ∂_s L is large there;
- in a slot (k_z = 0) the reduced system has k⊥² = 4k²/3 instead of k²;
- strongly evanescent harmonics cannot be represented at all.

Small corrugations can instead be replaced by an equivalent thin dielectric layer, for which GEM is exact
(synchronous wake):
- **Equivalent layer.** Take a bore radius a and corrugations of depth h, period p and gap g, with h, p ≪ a
  (K. Bane, G. Stupakov, PRST-AB 6, 024401 (2003)). A slot is a short-circuited parallel-plate line, so the wall
  has the surface impedance Z_s = −iZ₀k h g/p. A dielectric layer of thickness h has Z_s = −iZ₀k h (ε − 1)/ε.
  The two are equal for

  `wall { radius = a + h }`  and  `dielectric { epsilon = p/(p − g); r_in = a; r_out = a + h }`.
- **Leading order in h/a:** k₀ = √(2p/(a h g)), 1 − β_g = 4hg/(ap), κ = Z₀c/(2πa²).
- **The modal theory of the layer converges to these values as h/a → 0** (a = 1 mm, p = 230 µm, g = 115 µm,
  ε = 2):

  | h | k₀ layer / formula [1/mm] | 1 − β_g layer / formula | κ layer / formula [kV/pC/m] |
  |---|---|---|---|
  | 240 µm | 3.727 / 4.082 | 0.305 / 0.480 | 13.2 / 18.0 |
  | 60 µm | 7.968 / 8.165 | 0.107 / 0.120 | 16.6 / 18.0 |
  | 15 µm | 16.23 / 16.33 | 0.029 / 0.030 | 17.6 / 18.0 |

- **Code run** (h = 60 µm: λ = 789 µm, 380 GHz; 1 nC, σ_z = 50 µm, 39 mm of structure; 80 steps, 26 s serial).
  The on-axis wake behind the bunch has wavenumber 7.9586/mm against 7.9680 for the layer (−1.2·10⁻³) and
  amplitude 30.70 MV/m against 30.68 MV/m (+8·10⁻⁴).
- The leading-order formulas give 8.165/mm and 33.1 MV/m. That difference is the h/a correction of the
  equivalence, not a numerical error.

Limits:
- The layer describes the synchronous mode, i.e. the wake behind a bunch with σ_z ≳ p.
- It does not describe the higher slot resonances, Smith–Purcell emission (p > λ/2), or the reflection at the
  ends of the structure.
- Open structures without a jacket (rings) would need an anisotropic ε: the metal annuli short E_r and E_φ.

**Limits.** Backward waves are outside the model: reflections at the ends of the medium, at steps and at the jacket
in −z are missing; gratings and dielectric laser accelerators are out of scope. The energy flow of non-synchronous
fields follows the reduced system (above). A laser in a dense medium has the index (4 + 3χ)/(4 + χ), and the step
must resolve its dephasing, k (n − 1) Δz ≲ 1 (no gain over full PIC for lasers in glass; none needed in vapours).
The medium has no dispersion (for a resonant medium: section "Bound electrons"). Not combined yet:
`numerics.theta_stiff`, `numerics.beam_consistent`; the medium must stay inside `grid.r_absorber` or a wall.

## Bound electrons: a resonant medium (Maxwell–Bloch), e.g. Rb vapour at 800 nm

The block `bound_electrons { … }` adds the bound electrons of a neutral gas as a resonant medium
(`docs/input_deck.md`). Motivation: the ionization of Rb vapour by an 800 nm pulse (AWAKE). The laser lies between
the D1 (795 nm) and D2 (780 nm) lines, and at ionizing intensities the Rabi frequency of these transitions exceeds
the detuning by an order of magnitude (10¹² W/cm²: Ω ≈ 9·10¹⁴ s⁻¹ vs Δ = 1.5·10¹³ s⁻¹ for D1). The transitions
saturate, and a linear (Lorentz) model does not apply: the medium is a V-type atom with its density matrix.

**Model.**
- Every cell centre carries, on `n_phi` angles, the 3×3 density matrix ρ of a V-type atom: ground 0, excited 1, 2.
- H = [[0, −a₁E, −a₂E], [−a₁E, ω₁, 0], [−a₂E, 0, ω₂]], with E the field along the laser polarization (x; scalar
  dipole).
- a_j = d_j/(e a₀ α) is the Rabi frequency per unit field. The effective dipoles come from the oscillator
  strengths: d_j² = f_jℏe²/(2mω_j), i.e. D1 1.73 e a₀, D2 2.44 e a₀. The weak-field limit is then exactly the Lorentz
  susceptibility χ = n_a Σ f_j/(ω_j² − ω²).
- The carrier is resolved (no rotating-wave approximation).
- Polarization P = n_a Σ_j cP_j Re ρ_0j. The medium current J = ∂_t P enters the field equations like the
  polarization current of a dielectric (section "Dielectric media"):
  - the half-cell current n_a(P_n − P_{n+1})/h_n goes into the L update;
  - the slice current from the trapezoidal rule of the half-cell currents goes into the R update (s-trapezoid of
    both levels).
- Level s¹ is advanced with the fields of the current pass and committed with the final fields of the slice.
  Level s⁰ is recomputed from the stored slices. There is no state between steps: with s = z every level is a
  fresh plane of atoms.

**Ionization (`ion = <ion block>`, depopulation).**
- The atoms are the neutral atoms of an ionizable ion species.
- Every level ionizes with its own ADK rate: ground 4.177 eV; excited I_p − ℏω_j ≈ 2.6 eV, beyond barrier
  suppression already at 10¹¹–10¹² W/cm². The rate is the standard ADK (l* = n* − 1, factor 2l + 1, m = 0; ground s,
  excited p; `AdkRates::setup` with the orbital quantum numbers, ctest `adk`), the same form as VLPL's field ionization
  (Alexander, 2026-11-09). Before, the bound electrons used the l* = 0 prefactor of the ion species without 2l + 1: the
  standard rates are 0.418 (5s), 0.719 (5p₁/₂) and 0.708 (5p₃/₂) of those.
- In ρ the level k decays as e^{−w_k t} and the coherence kl as e^{−(w_k+w_l)t/2}. The trace is the neutral
  fraction; the oscillators are depopulated, and the removal of their dipoles is part of J.
- The macro-atoms of the species ionize 0 → 1 with Σ_k p_k w_k (populations at their position). So the grid's neutral
  fraction is the expectation of the particle ionization, and both use the same ADK tables.

**Discretization.**
- One step per half-cell: Strang splitting of the losses (exact exponentials) around a unitary Cayley step
  ρ → UρU⁺, U = (1 + iK)⁻¹(1 − iK), K = (h/2)H(Ē), with Ē the midpoint field. It is unconditionally stable, second
  order, and keeps the trace without losses.
- The transition frequencies are pre-warped (ω → (2/h) tan(ωh/2)), which makes the free precession exact. Without
  this the resonance of the scheme would sit 0.3 % low at ωh = 0.2, which near a line changes χ by factors.
- The coupling is scaled by tan x/(x cos x), x = ω_j h/2. This removes the second-order loss of a resonant drive by
  the midpoint average and the Cayley map: Rabi flopping error 0.023 → 0.004 at h = λ/32.
- m = 1 on the axis: E_r,₁(0) = −iE_φ,₁(0) (regularity). Before this the first cell saw half of E_r, and the phase of
  the laser on the axis was 20 % short.
- The slice current from the local ∂_t P of the discrete state would be a small difference of two large terms. It
  failed (27 % of the static χ), so the trapezoidal rule is used, as for the dielectric.

**Tests (`tests/bound.sh`, `tests/bound.py`; ctest `bound_serial`, `bound_openmp`):**

1. **Rabi flopping** (`tests/bound_rabi.deck`): a thin resonant line (no effect on the pulse), Gaussian pulses of area
   π/2, π, 3π/2, 2π. The excited population after the pulse is compared with the two-level Schrödinger equation
   without the rotating-wave approximation, integrated (RK4) in the code's own field at the atoms:

   | area | code | reference | difference |
   |---|---|---|---|
   | π/2 | 0.4982 | 0.4992 | 1.0·10⁻³ |
   | π | 0.99998 | 0.99999 | 1.1·10⁻⁵ |
   | 3π/2 | 0.5054 | 0.5024 | 3.1·10⁻³ |
   | 2π | 5.3·10⁻⁵ | 1.0·10⁻⁵ | 4.3·10⁻⁵ |

   The node alone converges as h²: 3π/2 at h = λ/32, λ/64, λ/128, λ/256 gives 0.5038, 0.5009, 0.5002, 0.5001 against
   0.5.
2. **Weak field in Rb vapour** (`tests/bound_linear.deck`: D1 + D2, 4·10¹⁷ cm⁻³, an 840 nm pulse, 50 µm). The spectral
   phase of the on-axis field is compared with (n(ω) − 1)ωz of the Lorentz susceptibility of the two lines, after
   dividing by a vacuum run (diffraction). Over χ = 1.3–4.1·10⁻³ the rms difference is 0.24 % of the phase; the
   amplitude is unchanged to 1 %.
3. **Static limit** (`tests/bound_static.deck`): a line at 10 ω0 (χ = 0.01, ω_j h = 0.24) against the dielectric
   ε = 1.01. The group delays differ by the dispersion of the line, 1.096·10⁻⁴ against the Lorentz 1.010·10⁻⁴; the
   bound and dielectric n_g − 1 agree to 0.17 % after it.
4. **Ionization** (`tests/bound_ionize.deck`: a thin Rb vapour as a neutral ion species, 33 fs). The neutral
   fraction on the axis is compared with the V-type atom with ADK losses per level, integrated in the code's field:

   | a0 | ionized | grid | reference | particles vs grid (ionized fraction, area mean) |
   |---|---|---|---|---|
   | 4·10⁻⁴ | 32 % | 0.6806 | 0.6774 | 0.0054 vs 0.0056 |
   | 10⁻³ | 96 % | 0.0351 | 0.0412 | 0.2174 vs 0.2195 |

   (dζ = λ/64; at 10⁻³ the residual 3 % neutrals converge with dζ: grid − reference 9.5, 5.8, 2.4·10⁻³ at λ/32, λ/64,
   λ/128.)

   At a0 = 4·10⁻⁴ ground-state ADK alone leaves the atoms neutral; the 32 % come almost only from the resonantly
   excited 5P. Rb then ionizes completely at a0 = 5·10⁻⁴ instead of ~10⁻³ (ground-state ADK alone at 10⁻³: ~31 %). The
   resonant excitation moves the ionization front of the vapour. A scan of the neutral fraction on the axis (same deck,
   dζ = λ/64, standard ADK):

   | a0 | 3·10⁻⁴ | 4·10⁻⁴ | 5·10⁻⁴ | 6·10⁻⁴ | 7·10⁻⁴ | 8·10⁻⁴ | 10⁻³ | 1.2·10⁻³ | 1.5·10⁻³ |
   |---|---|---|---|---|---|---|---|---|---|
   | neutral | 0.997 | 0.681 | 0.0019 | 0.0022 | 0.011 | 0.025 | 0.035 | 0.0023 | 0 |

   Above 5·10⁻⁴ the residual neutral fraction grows again up to 10⁻³ before ground-state ADK takes over: the
   stronger drive presumably shifts and saturates the D lines (less time-averaged 5P population), so the excited-state channel
   weakens. (With the earlier l* = 0 rates the table above read 42 % at 4·10⁻⁴ and 97 % at 10⁻³.)

**Backends.** The medium runs on all backends.
- Engine (OpenMP, CUDA): node kernels per slice in the device march: field at the nodes, Bloch step, projection to
  the modes, commit with the R/L correction. The current enters the slice solve and the macro-atoms ionize with the
  populations on the device. The host sets the atom densities of the step and the atoms entering the block; the
  state is uploaded before every march and downloaded after it.
- MPI: the atoms of both levels at the block edge travel in the F message.
- Agreement with serial (ionizing Rb deck, `tests/mpi.sh`, ctest `bound_gpu_emulation`):
  - OpenMP and the GPU emulation agree to 1e-9 (maps identical);
  - the pipelined step on one rank and 2 or 3 ranks are bit-identical, on the host and in the device march.

**Limits.**
- Scalar dipole along x: circular polarization and the orientation of other field components are not modelled.
- No hyperfine, Zeeman or Doppler structure; T1 and T2 are optional constants.
- ADK for the excited 5P: the standard form with l = 1, m = 0 and the 5P binding energy (beyond barrier suppression
  the rate is capped at the maximum of the ADK expression, as for all levels). The ion species (block `ion`) keep the
  l* = 0 prefactor for now (open: whether they should get the standard form too).
- The physics questions of the Rb case (the choice of the V-type atom, ADK per level) were decided by Alexander.

## Radiation reaction of beams (`numerics.radiation_reaction`)

For long-scale lepton acceleration and wigglers: the energy the beam particles lose by incoherent synchrotron
emission at wavelengths far below the grid (betatron or wiggler radiation; the coherent, resolved part is in the
fields). `classical` applies the leading Landau–Lifshitz drag; `stochastic` the quantum recoil of discrete photons,
whose noise adds energy spread; `gaussian` the Fokker–Planck model, for comparison.

**Model.** Classical synchrotron limit (χ ≪ 1), local constant crossed field, unit charge and mass M = 1/|q/m|
(electrons, positrons, muons, protons). With K = ħω₀/(m_e c²) (code units: t in 1/ω₀, fields in m c ω₀/e),
χ = K (q/m)² γ [(E + v×B)² − (v·E)²]^{1/2}; a sub-step Δt of the beam push emits on average
Λ = (5/(2√3)) α (M/K) χ Δt/γ photons with the one-photon moments m₁ = (4√3/15) χγ and m₂ = (11/12) χ²γ²
(units M c²): Λm₁ is the Landau–Lifshitz loss, Λm₂ the Sokolov–Ternov quantum excitation.
- `classical`: the loss S = Λm₁.
- `stochastic`: S = 0 with probability e^{−Λ}, otherwise S ~ Gamma(k, θ) matched to the conditional mean
  r₁ = Λm₁/q and variance σ² = (qΛm₂ − Λ²m₁²e^{−Λ})/q² of the compound-Poisson sum of the photons
  (q = 1 − e^{−Λ}, k = r₁²/σ², θ = σ²/r₁): a zero-inflated Gamma law (N. Elkina and A. Pukhov, *Aggregating soft-photon recoil with a
  positive finite-step sampler*, [arXiv:2611.26402](https://arxiv.org/abs/2611.26402); here in its frozen-step form
  with the classical moments, without the state-feedback correction, which is negligible at ≪ 1 photon per sub-step). Mean and
  variance are exact for any Λ and S ≥ 0: a particle never gains energy by radiating. The classical synchrotron
  photon spectrum is itself close to a Gamma law (k = 0.30 for one photon), so the shape of the loss distribution is
  good for any number of photons per sub-step (Wasserstein distance to the exact compound-Poisson sum ≤ 0.025 σ for
  Λ = 0.3…100).
- `gaussian`: S = Λm₁ + (Λm₂)^{1/2} N(0,1); lets particles gain energy.

S is removed along u after the Lorentz push of each sub-step; χ and Λ are taken from the momentum before it and
from the fields at the particle, the external fields (undulators) not averaged over the sub-step (radiation goes
with |F|², the kick with the averaged F). The random numbers are a hash of the particle state at the start of the
sub-step, not of the order in which the particles are pushed. The serial code, the engine (OpenMP, GPU) and the MPI
pipeline reproduce each other's beam states only to rounding, so their random draws differ and stochastic runs agree
statistically (the `classical` model agrees to rounding).

**Undulators.** In an undulator the local constant-field kernel gives the mean loss exactly (Larmor) but not the
variance: for K ≲ 2 the photons are the undulator harmonics, not a synchrotron spectrum. Inside an `undulator` block
the variance (m₂) is therefore multiplied by F(K)/(A K), with the quantum diffusion
d⟨Δγ²⟩/dz = c r_e ƛ_C γ⁴ k_u³ K² F(K) (c = 14/15 helical, 7/15 planar with the peak K) and
F(K) = A K + 1/(1 + a K + b K²); A K is the local-field limit (A = 1.4174 helical, 1.2032 planar).
`tools/undulator_diffusion.py` computes the rate from the classical radiation integral over all harmonics (Jackson
14.67): helical: Saldin, Schneidmiller and Yurkov's fit (a, b) = (1.5, 0.95) agrees to 0.5 % for K = 0.25…3;
planar: (a, b) = (1.34, 0.43) fitted, within 0.8 % for K = 0.25…4. The factor is 1.29 at K = 1 (planar), 1.20
(helical), 1.93 / 1.71 at K = 0.5, and → 1 for a wiggler. K is the local value (ramps, tapers). The coherent
emission that the grid resolves is in the fields; the incoherent loss added here is the spontaneous emission of the
real electrons (with a quiet beam loading the macroparticles add little incoherent emission of their own).

**Thin chicanes.** With `bend_angle` and `bend_length` (and `dipoles`, default 4) in a `chicane` block, the
incoherent synchrotron radiation of the dipoles is applied with the chicane, in one draw per particle: the field
B = p_ref θ/(e L), χ ∝ γ of the particle, the path n L; Λ = (5/(2√3)) α γ θ n photons. One draw of a thin element
can carry many photons; the zero-inflated Gamma keeps the exact zero-loss probability, mean and variance. The
transverse effects of the dispersion (emittance growth) are not modelled, as for the thin chicane itself.

**Validity.** χ ≲ 10⁻² (the quantum reduction of the emitted power, ≈ 1 − 5.95 χ, is not included), a loss per
sub-step small compared with γ. The photons are not tracked.

**Test** (`tests/radiation.sh`, ctest `radiation_<backend>`): 100 GeV electrons in a helical wiggler (λ_u = 1 cm,
K = 20.6, 7 cm, χ = 10⁻³, 8 photons per particle, 0.09 per sub-step), against an RK4 of the Landau–Lifshitz energy and
the Sokolov–Ternov variance: `classical` loss 1.0003 × reference; `stochastic` and `gaussian` mean loss within the
statistical error, rms γ 0.997 / 1.001 × Sokolov–Ternov; particles that gained energy: none with `stochastic`,
8.8 % with `gaussian`. Without the point evaluation of the wiggler field the loss was 1.3 % low (sinc² of the
sub-step average). Planar undulator, K = 1, γ = 2·10⁵, 100 periods of 1 mm: mean loss = Larmor (1.0003), rms of
(stochastic − classical) 1.013 × the radiation integral (the local field alone would give 0.878). Thin chicane
(10 GeV, 4 × 2.5 mrad × 0.2 m, Λ = 2.1): zero-loss fraction 0.1212 against e^{−Λ} = 0.1217, mean Λm₁ and variance
Λm₂ (1.015, statistical error ~1 %); no energy gain (Gaussian: 24 % of the particles).

## Muons, pions and other heavy bunch particles (`bunch.species`, `bunch.particle.mass`, `bunch.particle.charge`, `bunch.decay`)

A bunch may consist of particles of any mass and any charge. The charge-to-mass ratio is stored per particle, so
all beam pushes (serial, engine on CPU and GPU, MPI pipeline, mean-field push), the transport elements and the
output use the mass and charge of the bunch.

```
bunch witness { species = muon-;  energy = 500 MeV;  ... }                     # kinetic energy (gamma - 1) M c^2
bunch pions   { species = pion+;  ... }                                        # decays into mu+ (pions_mu), these into e+ (pions_mu_e)
bunch stable  { species = pion+;  decay = off;  ... }                          # the same without decay
bunch smooth  { species = pion+;  decay_products = off;  ... }                 # pions lose weight, no muons
bunch muons   { species = muon-;  ... }                                        # decays into electrons (bunch muons_e)
bunch kaons   { particle.mass = 493.677 MeV/c^2;  particle.charge = -1;  lifetime = 12.38 ns;  ... }
bunch carbon  { particle.mass = 11.9967 u;  particle.charge = 6;  energy = 52.9 GeV;  ... }   # C6+, energy of the whole ion
```

- **Species:** `electron`, `positron`, `proton`, `antiproton`, `muon-`, `muon+` (105.6583755 MeV/c²), `pion-`,
  `pion+` (139.57039 MeV/c²); short forms `mu-`, `mu+`, `pi-`, `pi+`. Any other particle: `particle.mass` (units `m_e`,
  `m_mu`, `m_pi`, `m_p`, `u`, `MeV/c^2`, `GeV/c^2`, `kg`) with `particle.charge`, the charge of one particle in units
  of e (any value except 0, default 1; e.g. 6 for C⁶⁺, −1 for K⁻). The keys carry the prefix `particle.` because
  `bunch.charge` is the total charge of the bunch. The charge state of a bunch particle is fixed (no ionization or
  stripping; the ions of the plasma do ionize, see "Mobile ions"). The radiation reaction (∝ M⁻³) is implemented
  for the charge ±e only and is refused for other charge numbers. In the openPMD files `charge` is
  particle.charge × e and `weighting` the number of real particles.
- **Energies** in the deck, in `bunches.txt` and in the summary are kinetic energies of that mass; momenta in the
  particle files and the normalized emittance are in units of M c; the openPMD files carry the mass.
- **Slow particles:** the beam push advances every particle from the plane z to z + Δ and moves it in ζ by
  (v_z/c − 1) c Δt exactly, so a particle of any γ falls back correctly (a 500 MeV muon, γ = 5.7, by 15.6 mm per
  metre). Particles slower than `numerics.vz_min` (0.8 c: γ < 1.67) return to the streaming particles and are not
  meant to be bunch particles. Two things to watch:
  - the window must hold the path of the bunch in ζ: Δζ = ∫ (1/β − 1) dz;
  - a slow bunch with a noticeable space charge needs steps with Δ (1/β − 1) ≪ σ_z: within a step the bunch moves
    through its own field of the level s⁰, which stays where the bunch was. A 100 pC muon bunch of 500 MeV,
    σ_z = 200 µm, in vacuum loses 95 keV per particle over 1 m with Δ = 2 cm (slip 310 µm per step), 22 keV with
    5 mm and 0.2 keV (nothing) with 1 mm; test bunches are not affected (1 pC: 1 keV with 2 cm).
- **Decay** (`decay`, `lifetime`): muons and pions carry their proper lifetimes, 2.1969811 µs (cτ = 658.64 m) and
  26.033 ns (cτ = 7.8045 m), and **decay by default**; `decay = off` switches it off (default on for muons and
  pions: accepted by A. Pukhov on 2026-12-06). Any other species decays when it is given a `lifetime`; `lifetime`
  also replaces the built-in value. There are two schemes:
  - **Weight loss** (any species with `lifetime`; muons and pions with `decay_products = off`): every
    macroparticle keeps its orbit and loses weight with its proper time, q → q exp(−Δt/(γτ)), per sub-step of the
    beam push with the mean of 1/γ before and after it. The charge of the bunch in `bunches.txt` is the surviving
    charge. No random number, the current of the bunch falls smoothly. The decay products are not followed.
  - **Decay with the charged product followed** (`decay_products`, on by default for pions and muons): π± → µ± ν
    and µ± → e± ν ν̄. Both, without breeding macroparticles, and `decay_products = on` as the default (for the whole VLPL family) were
    accepted by A. Pukhov on 2026-12-06; `decay_products = off` switches back to the weight loss. The in-place
    scheme below is how the condition "no breeding" is met. Every macroparticle **turns into one
    macroparticle of the daughter with the same weight** at its own decay time, so the number of macroparticles
    never grows. The decay time is drawn when the bunch is loaded (proper lifetime −τ ln U from the seed
    `numerics.radiation_seed` and the number of the macroparticle in its bunch, carried by the
    particle and counted down with its proper time; for a muon born from a pion, at its birth), so the decays
    follow the exponential law exactly and do not depend on the step, the backend or the number of ranks. The
    daughter keeps the position and the sign of the charge; the neutrinos are not followed. The daughters form
    bunches of their own after those of the deck, empty at the start: `<name>_mu` for the muons of a pion bunch,
    `<name>_e` for the electrons or positrons of a muon bunch, `<name>_mu_e` at the end of the chain π → µ → e.
    They have their own rows in `bunches.txt` (energy and emittance with their mass), their own openPMD species,
    and the radiation reaction uses their mass. The conversion happens at the end of the push sub-step in which
    the time runs out (`numerics.beam_dz_max`). A bunch that decays this way is as noisy as its macroparticles:
    N decays give a relative noise 1/√N in the daughter charge.
    - **π → µ ν:** two-body decay, p\* = (m_π² − m_µ²)/(2 m_π) = 29.792 MeV/c in an isotropic direction in the
      pion frame, boosted with the pion's velocity; the branching ratio (99.988 %) is taken as 1. In the lab the
      muons of pions of the energy γ m_π c² have a flat spectrum between γ(E\* − βp\*) and γ(E\* + βp\*),
      E\* = 109.778 MeV (0.573 to 1 of the pion's energy for γ ≫ 1), and angles up to asin(p\*/(m_µ βγ)): the
      window and r_max must hold them (a 500 MeV pion: 63 mrad, and the slowest muon falls back by 44 mm per
      metre). `product_lifetime` replaces the lifetime of these muons (tests).
    - **µ → e ν ν̄:** the electron has the Michel spectrum of unpolarized muons in the muon frame,
      dN/dx = 2x²(3 − 2x), x = 2p\*/m_µ ≤ 1 (m_e neglected in the spectrum; mean energy (7/20) m_µ = 36.98 MeV,
      largest 52.83 MeV), isotropic, boosted with the muon's velocity. Polarization (muons from pion decays are
      polarized, which correlates the electron direction with the muon spin) is not included.
    - **Model limit, slow and backward electrons:** an electron emitted backward in the frame of a muon of a few
      γ moves slowly or backward in the lab (p_z = γ(p\* cos θ\* + β E\*) can be negative), and the window that
      moves with c cannot follow it as a bunch particle. As for every bunch particle, a decay electron with
      v_z < `numerics.vz_min` (0.8 c) leaves the beam list at the next push and crosses the window once as a
      streaming particle (its current is deposited while it does), then it is gone; it is no longer in
      `bunches.txt` or in the bunch output. For isotropic decays the fraction is
      f = 0.9 (1 − β)/(1 − 0.8 β) of the decays (massless electron, any x): 39 % for γ_µ = 2, 6.5 % for 5.73
      (500 MeV), 2.2 % for 10, 0.56 % for 20, 0.09 % for 50 (≈ 2.25/γ²). The number of macroparticles that left
      this way is in the last line of the run ("particles returned from the beam list to streaming"); their
      charge is the charge of the muons that decayed less the charge of the `_e` bunch. The electrons that stay
      have angles up to 37° (v_z = 0.8 c): most of them leave through r_max within a few r_max.
  - Not implemented, for comparison: a smooth version in which the parents lose weight and the shed weight is
    collected into daughter macroparticles. A decay fills a broad spectrum (π → µ: ± β p\*/E\* = 27 % for γ ≫ 1;
    µ → e: the whole Michel spectrum) and a cone, so each parent would have to feed several daughters per step
    (momentum bins × steps): the list grows with the number of steps unless the daughters are merged again (a
    merge per slice and momentum bin every step, which changes the emittance). The in-place conversion costs one
    comparison per particle and step.

Checks (ctest `muon_<backend>`, `tests/muon.sh`; ctest `pion_decay_<backend>`, `tests/pion_decay.sh` with `tests/pion_decay.py` and `tests/muon_products.py`; parts of
`tests/mpi.sh`):

| check | reference | result |
|---|---|---|
| µ⁻, µ⁺, π⁻ test bunches of 500 MeV in a linear plasma wake (7 × 10¹⁴ cm⁻³, weak 10 GeV driver, 17 cm): ⟨ζ⟩ and energy at every step | the 1D equations of motion of the mass M in the on-axis E_z(ζ) of the run (`tests/muon_orbit.awk`, RK4), i.e. the orbits of the 1D wake Hamiltonian H = γ − u_z − (q/M) ∫E_z dζ | µ: slip 2652 µm (13 c/ω_p, two plasma periods) within 0.05 µm, energy oscillation of 1.03 MeV within 0.010 MeV; π⁻: slip 4194 µm within 0.03 µm, 0.66 MeV within 0.008 MeV. The same reference with the electron or the proton mass misses by 5.3 and 480 MeV |
| slip of the muon over 17 cm | (1/β − 1) z of the initial energy: 2647.4 µm | 2652.2 µm (the muon is slower on average: 0.18 %) |
| µ⁺ against µ⁻ at the same phase | opposite energy change | ratio −1.003 |
| `particle.mass = 105.6583755 MeV/c^2; particle.charge = -1` | `species = mu-` | energies agree to 0.0002 MeV (different random sample) |
| arbitrary charge-to-mass ratio: C⁶⁺ (`particle.mass = 11.9967085 u; particle.charge = 6`, 52.88 GeV) and antiprotons (4.44 GeV) at the γ of the muon in the same wake | the same 1D equations with the force Z e E_z | C⁶⁺: ⟨ζ⟩ within 0.001 µm (slip 2647 µm), energy within 0.031 MeV of a swing of 6.20 MeV (the reference with the charge +e misses by 5.2 MeV); energy change C⁶⁺/µ⁺ at the same phase 5.993 (6); antiprotons 0.005 µm, 0.010 MeV of 0.97 MeV |
| openPMD file of α particles (`particle.mass = 4.001506 u; particle.charge = 2`, 100 pC) | charge 2 e, mass, Σ weighting × 2 e = 100 pC | 2 e, 4.001506 u, 100 pC |
| switches: `decay = off` for µ⁻, `decay = on` for a pion bunch; `lifetime` for a species given by its mass | 100 pC; the exponential law | 100.0000 pC; 99.1659 pC; 99.9731 pC |
| decay over 1 m, 100 pC: µ⁻ 500 MeV; π⁻ 2 GeV; π⁺ 2 GeV with `lifetime = 2 ns` | 100 pC × exp(−z/(βγcτ)): 99.9731, 99.1659, 89.6704 pC | 99.9731, 99.1659, 89.6704 pC (all printed digits) |
| π → µ ν (`tests/pion_decay.deck`: 20000 π⁻ of 500 MeV with `lifetime = 40 ps`, 20000 π⁻ of 2 GeV with 10 ps, 20000 π⁺ of 500 MeV with the pion lifetime; vacuum, 5 cm) | macroparticles conserved; N exp(−z/(βγcτ)) at 51 planes | pions + muons (+ electrons) = 20000 at every step; at 5 cm 7801 / 6751 / 19969 pions (expected 7872.4 / 6722.4 / 19971.4; largest deviation over all planes 1.2 / 1.5 / 1.3 σ of the binomial law) |
| every muon in the pion frame | E\* = 109.7782 MeV, p\* = 29.7921 MeV/c | γ(E − βp_z) = E\* within 5 × 10⁻¹², \|p\*\| within 6 × 10⁻¹¹ |
| muon spectrum in the lab (kinetic energy) | flat on [264.16, 530.62] MeV (500 MeV pions), [1121.48, 2032.94] MeV (2 GeV); mean 397.39 / 1577.21 MeV; rms 76.92 / 263.12 MeV | edges [264.17, 530.59], [1121.70, 2032.91]; mean 397.17 / 1581.42 MeV (−0.3 / +1.8 σ); rms 76.82 / 264.61 MeV; Kolmogorov–Smirnov D√n = 0.77 / 1.35 (1 % level 1.63; n = 12199 / 13249) |
| largest muon angle | asin(p\*/(m_µ βγ)) = 63.094 / 18.434 mrad | 63.094 / 18.434 mrad; ⟨p_T⟩ = 23.42 / 23.32 MeV/c (π p\*/4 = 23.40) |
| weights | a pion and the muon it turns into have the same weight | identical (spread 0) |
| µ → e ν ν̄ (`tests/muon_products.deck`: 40000 µ⁻ of 500 MeV and 40000 µ⁺ of γ = 2 with `lifetime = 4 ps`; vacuum, 5 mm): muons left | N exp(−z/(βγcτ)): 19109.1 / 3602.4 at 5 mm | 19002 / 3544 (largest deviation over 50 planes 1.9 / 1.6 σ) |
| electrons with v_z ≥ 0.8 c (the others leave the beam list) | decays × (1 − f), f = 0.9(1 − β)/(1 − 0.8β) = 0.0650 / 0.3925: 19632.8 / 22145.9 | 19615 of 20998 decays (−0.5 σ) / 22170 of 36456 (+0.3 σ) |
| electrons boosted back to the muon frame (sample not touched by the cut, n = 19425 / 21801) | Michel distribution F(x) = x³(2 − x); mean energy (7/20) m_µ = 36.980 MeV; isotropic | x ≤ 0.99999; Kolmogorov–Smirnov D√n = 1.16 / 1.05 (1 % level 1.63); mean 37.148 / 37.065 MeV (+2.1 / +1.1 σ); cos θ\*: D√n = 0.87 / 1.43 |
| lab spectrum of the electrons of the monoenergetic muons | boosted Michel distribution (quadrature over the angle); mean 227.64 / 99.74 MeV; end point γ(1 + β) m_µ/2 = 601.01 / 197.16 MeV | D√n = 1.28 / 1.21; mean 229.54 / 100.23 MeV; largest 595.25 / 196.18 MeV |
| chain π → µ → e (40000 π⁻ of 2 GeV, `lifetime = 1 ps`, `product_lifetime = 2 ps`; 5 mm) | Bateman populations averaged over the flat muon spectrum: 13444.8 pions, 19593.4 muons, 6892.9 electrons with v_z ≥ 0.8 c | 13239, 19832, 6865 (largest deviations 2.3, 2.8, 0.4 σ) |
| macroparticles of that run | beam list at the end + returned to streaming = loaded | 104360 + 15640 = 120000 |
| engine, GPU and MPI with decay products | serial run | OpenMP engine identical (`bunches.txt`, 510 and 408 rows); CUDA build on an RTX 5090 (other compiler and machine): both tables within 10⁻¹², 15640 = 15640 particles returned to streaming; MPI: see below |
| `decay_products = off` | weight loss, 1 pC × exp(−z/(βγcτ)) = 0.393619 pC, 20000 pions, no muon bunch | 0.3936 pC, 20000 |
| MPI | serial run | 1 rank pipelined identical; 3 and 4 ranks, a 3 → 2 rank restart and the device emulation agree to 1e-6 (wake orbits; weight-loss decay with the mean-field push); decays with products (π → µ, µ → e, the chain): 1 rank pipelined identical, 3 ranks, mean-field push on 4 ranks, a 3 → 2 rank restart and the device emulation agree to 10⁻⁹, the same number of particles returned to streaming |

The test also runs on a GPU (`sh tests/muon.sh build-gpu/gempic_rz cuda`: passed on an RTX 5090 with the same numbers).

Example: `examples/muon_taper/`, a muon behind an electron driver in a plasma whose density falls along z so that
the muon stays in one bucket of the wake (README there).

## Corrections of earlier versions

1. **Bunch self-fields** (found with the ion-collapse benchmark). Bunches now start with their relativistic vacuum
   field: R = 2E_perp from the discrete Poisson problem -Lap_perp psi = j_z, L = 0.
   Before, bunches started with R = 0. For v -> c the source of R
   (d_r E_z - j_r) vanishes, so the correct field never built up, and a bunch
   carried the field of a backward-moving charge (E_r = -B_phi): wrong sign and
   a spurious E_z. The Poisson problem uses the operator of the field solver, so
   a bunch in vacuum is an exact discrete equilibrium (E_z = B_z = L = 0).
2. **Deposition on the stretched grid.** Plain area weighting deposits volumes
   V_i that differ from the measures A_i of the solver's discrete Gauss law by
   O(R''/r) on a stretched grid (1.4% error in the field of a bunch in the
   transition zone). The deposition now adds a quadratic correction per interval,
   w = x + kappa x(1-x), with x linear in r^2. kappa is chosen so that
   V_i = A_i exactly: a uniform density is still deposited exactly, and the
   solver sees exactly the deposited charge.

3. **Slow particles that reach the next s-level** (found with the ionization-injection
   example, a0 = 2.5). A plasma electron in the laser moves forward by about
   (a0²/4) L sqrt(pi/2) while it crosses the pulse (γ − u_z = 1): 49 k0^-1 for
   a0 = 2.5, more than a step of 40 k0^-1. Such electrons reached z = s^1, were
   put on the beam list and then deleted there for v_z < 0.5. This broke charge
   conservation and made the fields blow up (E_z = 3 after 7 steps). Now a
   particle that reaches s^1 joins the beam list only if v_z >= vz_beam (0.9).
   Slower ones continue streaming in the next step, entering the zeta-march at
   their zeta; the first half-cell is pushed over the partial path. Beam particles
   slower than vz_min (0.8) return to streaming the same way, and no particle is
   deleted any more. Runs without such particles are unchanged bit for bit
   (regression test).

4. **Rear end of the window** (found with the numerical Cherenkov test in plasma).
   The current sum of the last slice used zero for the half-cell behind the
   window, which halved the source of R there. Now a zero-gradient closure is used.
   See "Numerical Cherenkov radiation" above.

5. **Self-fields of bunches with v < c** (found with the undulator tests at
   γ = 100). Bunches used to start with the v = c field, R = 2E_⊥ from
   −Lap_⊥ψ = j_z. A bunch with v < c slips backwards in the window, and the
   part of that field that is not its co-moving field stayed behind and
   exchanged energy with the bunch. A 16 µm, 107 pC bunch at γ = 100 gained
   0.13 % in energy in 8 cm, while its field energy fell by 19 %; this was
   independent of dζ, dz and dr. Now every bunch starts with the field of its
   own β: −(Lap_⊥ + γ⁻²∂_ζ²)ψ = j_z/β, R = (1 + β)E_⊥, L = (1 − β)E_⊥,
   E_z = −γ⁻²∂_ζψ. This is solved with the radial eigenmodes of the
   discrete Laplacian and a tridiagonal solve along ζ (`src/eigen.*`).
   - **Box size:** the box must hold the field of such a bunch, and the
     summary prints the smallest box that does (`docs/input_deck.md`, bunch
     block).
     - Radial: r_max ≥ γL; a closer wall shields the space charge like a beam
       pipe, by 1.4 % at r_max = γL for a γ = 100 bunch.
     - Window: gaps of min(10 √(a·max(a, γL))/γ, ln(100) r_max/(2.405 γ)) at
       both ends; behind the bunch after its slippage. The scheme sets E_z = 0
       at the front of the window, and a field cut off there acts as a uniform
       E_z on the whole bunch.
     - A larger box changes nothing: the FEL example gives the same bunching
       and radiation (3 digits) with r_max = 1.5 mm as with 2 cm, and runs
       16 % faster.
     - A capacitor estimate of the wall field, E_z ≈ Q/(ε0 π r_max²), does not
       apply: the field lines end radially on the wall. At r_max = 1 mm the
       capacitor estimate predicts ΔE/E = 3 × 10⁻³ for the bunch below; the
       code gives 1.6 × 10⁻⁵.
   - **Test (same bunch, no undulator, 8 cm):** mean energy 50.5889 →
     50.5899 MeV (2 × 10⁻⁵); field energy within 2 %. The gap was 70 µm, and
     the radial boundary was at 10 cm with a free-hand grid of 5 µm → 5 mm (the same with 2 mm ≥ γL).
     With a 2 µm gap the bunch loses 1.2 × 10⁻³ instead.
   - **Bunches with γ > 10⁵:** they keep the v = c field, unchanged.

6. **Pusher of the beam list** (found with the FEL tests). The Boris push does not keep the cancellation
   E + v × B ≈ 0 of a beam in its own field. Its error is a spurious force ~ (qE Δt)², and the beam sub-steps
   are large (`beam_dz_max`). At γ = 1000 (4 kA, σ_r = 10 µm, sub-step 0.625 mm) the radial force on the
   particles was 17 times the field force E_r/γ². The beam blew up from 10 to 30 µm in 0.6 m instead of
   growing by 2 µm. The beam list is now pushed with the Vay pusher (`numerics.beam_pusher = vay`), which is
   exact for E + v × B = 0 at any step: the force agrees with E_r/γ² to 1% at that sub-step. Streaming
   particles keep the Boris push; their steps are small.
7. **Undulator kick per step** (found with the GENESIS benchmark, `benchmarks/genesis_seeded`). The push kicks
   the momentum with the field at one point of the step. For the undulator field, a sinusoid in z, this
   overestimates the kick by 1/sinc(k_u Δz/2): the orbit amplitude was K/γ·(1 + (k_u Δz)²/24), 0.6 % too large
   at Δz = λ_u/16, and the resonance was shifted by 0.6 %·K²/(1 + K²). The undulator field is now multiplied by
   sinc(k_u Δz/2), the exact mean over the step.
8. **Time of the beam current in an undulator** (same benchmark). The beam push is a leapfrog: after a sub-step
   the position is at its end, the momentum half a sub-step earlier. In an undulator u⊥ turns by k_u Δz per
   sub-step, so the deposited current lagged by k_u Δz/2 in phase, a phase error of the FEL coupling of first
   order in Δz. The current is now deposited with the momentum at the time of the position (the half step
   completed with the external field, `velocityAtPosition` in `src/external.hpp`).
   In the 10 nm benchmark the power gain length went from 9.5 cm (before 7 and 8) to 8.7 cm (7) and 8.3 cm (7 and
   8); halving Δz or Δζ then changes it by less than 1 %.
9. **Beam push in the fields of one level** (found with the planar harmonics benchmark, `benchmarks/harmonics`).
   The beam list was pushed from s⁰ to s¹ in the fields of s⁰, first order in the step. In an undulator the
   large self-field of the beam turns with the wiggle angle, so the push used the field of a beam tilted by the
   angle of s⁰, and E + v × B no longer cancelled. A planar undulator with 4 kA (γ = 1000, K = 1.5, σ_r = 10 µm,
   zero emittance) at Δz = λ_u/16 blew the beam up from the tail forward: ε_n 0 → 2.8 µm and σ_x 10 → 21 µm in
   25 periods (λ_u/32: 0.04 µm), and the gain length came out 1.8 times too long. Now, with undulators, the beam
   is pushed again after the march of s¹, from s⁰ in the mean (F⁰ + F¹)/2, and its current of s¹ is deposited
   anew (`numerics.beam_field = mean`). At λ_u/16: ε_n 0.04 µm, σ_x 10.41 µm in 25 periods, the same as a full
   predictor–corrector with a second solve of s¹ (10.413 µm) and as the converged λ_u/64 run. Stable at λ_u/8.
   Extrapolating the field from s⁻¹ and s⁰ instead made it worse. Without undulators nothing changes
   (`auto` = `level`), bit for bit. Test: `tests/planar_step.sh`.
10. **Edges of transport elements inside a sub-step** (found with a FODO channel whose quadrupole lengths are
    not multiples of the sub-step). The push kicked the momentum with the field at one point of
    each sub-step, so a quadrupole or plasma lens acted over a whole number of sub-steps: an edge inside a sub-step
    changed its effective length by up to one sub-step, and a hard-edge solenoid (`ramp = 0`) gave no edge focusing
    at all. Now the field is averaged over the interval of the kick, [z − Δz/2, z + Δz/2]: an element contributes
    with the fraction it covers, a solenoid with the mean of B_z and of dB_z/dz (the exact integrated edge kick).
    Test (`tests/quad_edges.sh`, ctest `quad_edges`): six touching 4.37 cm quadrupoles (±100 T/m, γ = 1000) with the
    edges off the 5 mm sub-steps; the rms size ratio of a cold beam is x 0.63188, y 1.30038 against 0.63188 and
    1.30029 from the linear optics (before: x 0.72429, y 1.19758, 15 % and 8 % off); a hard-edge 5 T solenoid gives
    r 0.96046 against 0.95846 (before: 1.00000, no focusing). The single quadrupole of `tests/transport.sh`, edges
    on the grid, is now exact too (x 0.38374, y 1.64531; before 0.38409, 1.64493). Also on a GPU (RTX 5090).

## What is new compared with the prototype

- **Input deck:** the deck, with physical units, validation and overrides, replaces the `key=value` command-line parameters.
- **Several laser pulses:** each pulse has its own wavelength, focal position (initialized with wavefront curvature and Gouy phase), polarization (linear at any angle, or circular) and CEP.
- **Plasma profiles:** a piecewise-linear longitudinal profile, and a uniform, parabolic-channel or tabulated radial profile.
- **Several bunches:** electrons, positrons, protons, muons, pions or particles of any mass and charge (ions of a fixed charge state), with decay of the unstable ones (the charge-to-mass ratio is stored per particle), Gaussian or flat-top shape, offsets, and a waist position.
- **Ions:** mobile ion species and field ionization (see above).
- **Free-hand grids** along r, ζ and z, and **undulators** acting on the particles (see above).
- **Lasers from and to LASY files:** import (exact propagation, boundary injection) and export of envelope files.
- **Beams from files:** a bunch can be read from an openPMD file of any code or from a native data file (selection, placement, resampling), and **Fawley shot noise** gives the bunching noise of the real electrons for FEL start-up.
- **Dopant profiles:** an ion block can have its own density profile (`profile = own`), e.g. a nitrogen-doped section for localized ionization injection.
- **FEL diagnostics:** `fel.txt` gives the radiation energy, peak power and bunching factor at every step, so gain curves and saturation are read directly.
- **Transport elements:** quadrupoles, active plasma lenses, solenoids and thin chicanes (R56, delay) for matching and compressing a beam between stages.
- **Function parser:** profiles of plasmas, lasers, bunches and undulator tapers as expressions in the deck.
- **GPU and multi-core:** the parallel engine runs the time step on an NVIDIA GPU (`cuda`) or on CPU threads (`openmp`); see above.
- **Diagnostics:** `bunches.txt` holds the statistics of every bunch and of the self-trapped charge at every step. The output is in µm and pC. Each run saves `deck_used.txt` and `summary.txt`.

## Benchmarks against other codes

`benchmarks/` compares GEM-PIC-RZ with established codes on the same cases (details, scripts and data in
[`benchmarks/README.md`](benchmarks/README.md)):

- **Seeded FEL vs GENESIS 1.3 v4** at 10 nm and 0.8 nm. The power gain length agrees to 0.6 % at 0.8 nm and to
  4 % at 10 nm with GENESIS runs that include the physics GEM-PIC-RZ has beyond GENESIS: longitudinal space
  charge, and the widening of the beam by its transverse space charge. The benchmark found two numerical errors
  of the undulator coupling (corrections 7 and 8 below).
- **LWFA vs FBPIC** (a0 = 2, n0 = 3.5·10¹⁸ cm⁻³): the on-axis wake of the first period agrees to 1.6 % rms after
  100 µm, at 1/50 of the computing time. Behind the bubble the cold-plasma run has spurious oscillations that
  `plasma.smooth_length` removes (see "Bubble closure").
- **Ionization injection vs FBPIC** (N5+ dopant, a0 = 2.3, 200 µm): the injected charge above 5 MeV agrees to 10 %
  and its mean energy, energy spread and spectrum to 2–5 % at the same lab position of the bunch, at 1/50 of the
  computing time.
- **Laser evolution vs FBPIC and Wake-T** (6.8 fs, a0 = 1.5, 0.01 n_c, 300 µm): laser energy (depletion) to 1.3 %,
  red-shift to 0.002 k0 and peak field to 5 % against FBPIC, at 1/60 of the computing time; the envelope code
  Wake-T underestimates the depletion fivefold for this 2.5-cycle pulse.

## Checks

- **Prototype equivalence:** before the corrections, the deck version reproduced the prototype bit by bit (built without `-march=native`). The regression reference was regenerated after each correction and after the beam filter was introduced.
- **Bunch field in vacuum:** an ultra-relativistic flat-top bunch has E_r equal to Gauss's law to 0.05% outside the core, on stretched, free-hand (kinks inside the bunch) and uniform grids. The rms E_z (from macroparticle noise) is below 0.2% of E_r.
- **Ion collapse:** the benchmark uses n_b = 100 n0 and hydrogen. In the compression phase, the on-axis ion density agrees with a test-ion model (analytic bunch field, full blowout) to 1-3%. Deuterium collapses later by a factor of 1.418 (√2 = 1.414).
- **Immobile limit:** an ion species with a mass of 1e15 u gives fields identical to a run without ions.
- **ADK rate:** it equals the Landau rate for hydrogen and hydrogen-like ions to 1e-12, and the code-unit tables equal the SI formula.
- **Field ionization, hydrogen:** one level, a0 = 0.01 laser, fixed atoms. The ionized fraction over the disk agrees with 1 − exp(−∫w dt) in the same field: 0.02294 against 0.02288 (seed 12345; the Monte Carlo scatter is about ±1%).
- **Field ionization, nitrogen:** N⁵⁺ → N⁶⁺ → N⁷⁺ at a0 = 2.2, mobile ions. The charge-state fractions agree with the rate equations: 0.93568 / 0.05995 / 0.00437 (scatter about ± 0.001 / 0.001 / 0.0003) against 0.93667 / 0.05927 / 0.00406.
- **Laser focusing in vacuum:** a pulse started 0.2 mm before focus (w0 = 5 µm, zR = 98 µm) follows a0/√(1+((z−z_f)/zR)²) to within 3% over 0.4 mm. At focus it reaches 0.098 instead of 0.100.
- **Bunch initialization:** the initial rms sizes, emittances, energy spread and flat-top length agree with the deck.
- **Function profiles:** a deck with the plasma ramp, the Gaussian laser and a flat-top bunch written as functions (`tests/functions.sh`) reproduces the built-in profiles to rounding. In a tapered undulator, K = 0.5 → 0.8, the slippage is 8.83 µm against 8.78 µm from ∫(1 + K²/2)/(2γ²)dz.
- **Flying focus of several components (beats):** a J0 core (40 mrad) plus 0.2 J1 e^{iφ} (100 mrad), circularly polarized, fed through the absorber layer in vacuum, against an independent quadrature of the analytic field (`tests/flying_focus_beat.sh`): after 40/80/120 µm the rms difference of E_x is 0.06/0.10/0.15 % of a0, that of the J1 part 3/5/8 % of its rms (numerical dispersion of the 100 mrad cone, ~1.5 % in κ), and the intensity maximum, which turns around the axis on a circle of 1.15 µm with the beat period 190.7 µm, is within 0.04 µm of the reference. Both helicities (J1 part in mode 0, m_max = 1) and linear polarization (modes 0 and 2) agree; the same on a real GPU (RTX 5090). The field fed at level s is, after the step, the incident field of s − Δz/2 (a half-step lag of the feeding, also for a single component): the comparison is made there; without the shift the J1 part differs by κ₁Δz/2 in phase (10 % at Δz = 5 µm). For a beat the lag only turns the pattern by the constant angle (κ₁ − κ₀)Δz/2.
- **Sign checks:** in the PWFA example the electron witness is accelerated and focused. The same bunch as positrons is decelerated and defocused.

## Known limitations

- **Performance:** the ζ-march is sequential within a step. Parallelism comes from the particles and the radial grid within a slice (OpenMP/GPU), or from the pipeline over steps (MPI, serial step per rank). MPI combines with OpenMP threads (`backend = openmp`), not yet with the GPU engine.
- **Missing physics:** the energy that ionization takes from the laser (ionization current) and collisional ionization are not modelled. Ion species follow the plasma profile or their own (`profile = own`).
- **Laser envelope:** the built-in laser is initialized as a paraxial Gaussian beam (or, with `profile_function`, as the given field at z = 0 with flat phase fronts). The temporal envelope is not corrected for focusing (spatio-temporal coupling), which is fine for pulses much longer than a cycle. A pulse from a LASY file (`laser.file`) has no such limitation: it is propagated exactly.
- **Radial absorber:** it is a simple damping of R and has not been tested for reflection.
- **Density down-ramp injection (open, future work):** not reproduced (2–5x less trapped charge than FBPIC, step
  dependent; `benchmarks/downramp_fbpic`). Attributed to the GT2 frame of the particles; GT1 should describe it but
  produces stripes in the fields where plasma particles reach the next slow-time level inside the window. No solution
  yet; to be discussed before work starts.

## Logo

`docs/logo/`: light and dark versions of the logo (SVG with the lettering converted to outlines, and PNG at
twice the size), in the style of the [QUARZ](https://github.com/AlexMPukhov/QUARZ) logo. The G ring holds a
laser pulse on the axis, the bubble sheaths of its wake and a witness bunch; the amber sparks mark that it was
made with Claude. `gempic-rz-mark-{light,dark}`: the G alone on a transparent background;
`gempic-rz-avatar-{light,dark}`: a square 512 x 512 avatar (thicker lines for small sizes). File list and colours:
[`docs/logo/README.md`](docs/logo/README.md); `make_logo.py` regenerates the SVGs (fonts: Space Grotesk and
IBM Plex Mono, OFL).
