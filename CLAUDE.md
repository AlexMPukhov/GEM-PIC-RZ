# GEM-PIC-RZ: notes for Claude sessions

Read this first. README.md is the user documentation; docs/ holds the details.

- Owner: Alexander Pukhov (HHU Duesseldorf). Repository is PUBLIC: everything pushed is visible.
- Never call GEM-PIC(-RZ) "quasi-static" or a "quasi-static approximation": it keeps the slow derivative of the
  forward field (quasi-static = dropping ALL slow-time derivatives).
- Build/test: `cmake -B build && cmake --build build -j && (cd build && ctest)`; for many threads use
  `numerics.backend=openmp` and `OMP_PROC_BIND=false` in containers.
- Commit at milestones with descriptive messages. Larger features go on a branch with all tests passing; Claude
  pushes the branch and gives Alexander the compare link
  (`https://github.com/AlexMPukhov/GEM-PIC-RZ/compare/main...<branch>?expand=1`) with the test numbers; he merges.
- Every new feature gets a test (ctest) against an independent reference and an entry in docs/ and README.md.
- Testing aids: `-DCMAKE_CXX_FLAGS=-DGEMPIC_RANGE_CHECK` (every field/current access checked against the stored
  slices), an AddressSanitizer build, and `tests/mpi.sh <exe> <compare_columns> mpirun` for 2-4 ranks.
- **Setting up runs with a flexible radial grid (`radial_grid = table`): the grid must not reflect radiation back**
  (Alexander). (1) A cell larger than the transverse wavelength cannot carry the wave (discrete cutoff
  k_perp = 2/dr): it is thrown back. (2) Below the cutoff the numerical dispersion, k_perp,eff = (2/dr) sin(k_perp dr/2),
  falls as dr grows outward and acts like a lower refractive index: numerical total internal reflection of grazing
  waves. Estimate the largest k_perp = k theta that must leave the beam region (radiation cones of all relevant
  harmonics, also off-axis harmonics landing at the diagnosed frequency, e.g. for a planar undulator harmonic h' seen
  at h: gamma theta = sqrt((1 + K^2/2)(h'/h - 1)); diffraction of the smallest features), keep k_perp dr <~ 1 wherever
  it must propagate freely, let dr grow only outside that region or behind an absorber that removes it first, and
  stretch slowly. Symptom of a violation: fringes near the axis with a fixed radial wavenumber that disappear when the
  fine region is extended.
- Compile-check the CUDA build after every engine change, also without a GPU (nvcc catches what g++ does not,
  e.g. device lambdas in private member functions): `-DGEMPIC_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=90
  -DCMAKE_CUDA_COMPILER=<nvcc>` (nvcc from tools/install_cuda_pip.sh).
- **State of the work: `docs/STATUS.md`** (open items first, then the history of every feature with its branch,
  tests and Alexander's decisions). Read the paragraph of the feature you touch before changing it; add to it when
  a milestone is reached. Where things are:
  - Code paper: arXiv:2610.31622 (v1 source in `paper/arxiv_v1/`); journal version (J. Comput. Phys.) in
    `paper/gempic_rz.tex`. Code DOI 10.5281/zenodo.23600178.
  - Private, in AlexMPukhov/CLAUDE-notes `gem-pic-rz/`, never here: the FEL paper and its result data, flying-focus
    physics (Alexander continues it himself), self-field notes, the chain handoff. Public FEL benchmarks:
    `benchmarks/harmonics/`, `benchmarks/genesis_seeded/`.
  - MPI pipeline and GPU engine: `src/pipeline.cpp`, `docs/gpu.md`, `benchmarks/gpu/`, `benchmarks/jupiter/`
    (scripts and results of the scaling series). Check MPI with `tests/mpi.sh`; under Slurm use `--ntasks >= 4`.
  - Features with their README section and ctest: flying focus (`docs/flying_focus_handoff.md`,
    `benchmarks/flying_focus/`), LASY files (ctest lasy), thin intense beams (thin_ring), metal walls (wall_*),
    dielectric media (dielectric_*), bound electrons (bound_*), chained runs (`examples/chain_lwfa_fel/`, chain,
    mpi_chain, mpi_events), output volume (output_volume), openPMD z-plane snapshots (`docs/openpmd_zplane.md`,
    openpmd, openpmd_viewer), density files (`docs/density_file.md`, density_file_*), named deck blocks
    (deck_parser), muons / pions / decays (muon_*, pion_decay_*).
  - Agent skills (`skills/`, `docs/agent_skill.md`): after editing `docs/input_deck.md` or an example copied into
    the skill run `sh tools/sync_skills.sh`; the skills are public text, nothing from CLAUDE-notes goes in.
  - Deck keys, units and file formats are shared by the whole VLPL family (GEM-PIC-RZ is the reference): look up
    the existing name before adding one.
- Open physics issue: density down-ramp injection vs FBPIC (attributed to the GT2 choice): discuss with Alexander
  before working on it.
