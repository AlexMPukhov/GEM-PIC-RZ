# FEL paper: input decks and scripts

Inputs of the runs in A. Pukhov, *Free-electron lasers with the Galilean electromagnetic PIC method* (revised
version; v1 on arXiv as *First-principles simulation of free-electron lasers with the Galilean electromagnetic
particle-in-cell method: even harmonics of planar undulators*, arXiv:2611.01640, https://arxiv.org/abs/2611.01640).
Run with `gempic_rz <deck> [key=value ...]`; the overrides on the command line change single deck entries. Many
threads need `numerics.backend = openmp` (set in the decks here). Figure and table numbers are those of the revised
version (v1 numbers in parentheses where they differ).

| Paper | Deck | Notes |
|---|---|---|
| Table I | all decks below | parameters of all cases |
| Fig. 1, Table II (I) (coherent spontaneous emission, modes m = 0-3) | `../harmonics/emission.deck` | reference: `../harmonics/radint.py`, comparison `../harmonics/compare_emission.py` |
| Helical seeded amplifiers at 10 nm and 0.8 nm | `../genesis_seeded/gem.deck`, `gem_x.deck` | GENESIS 4 inputs in `../genesis_seeded/genesis*/`, comparison `compare.py` |
| Helical SASE to saturation (focused, shot noise) | `sase_focus.deck` | random loading: override line in the deck header |
| Table III (II), Fig. 2 (seeded planar FEL, reference at lambda_u/32) | `fel_clean.deck` + `grid.dz=0.3125mm numerics.beam_dz_max=0.3125mm` | 9 h on 64 cores, 44 GB |
| Fig. 3 (transverse structure at z = 0.9 m) | `fel_clean.deck` + `output.format=both output.every=1440` | lambda_u/16 |
| Step size lambda_u/16 vs /32 | `fel_clean.deck` | |
| GENESIS 4 steady state with h = 1, 2, 3 (Table III, Fig. 2) | `../harmonics/genesis/fel.in`, `fel.lat` | step lambda_u/16 as GEM-PIC-RZ; one period changes P1 by 0.1 %, L_g by 1.6 %, P3 by 6 % |
| Runs on the stretched radial grid (cost, quiet start, 3rd harmonic with M = 3) | `../harmonics/fel.deck` | see below |
| GENESIS 4 time-dependent run (cost) | `genesis_td/td_dz1.in` (standard step of one period, ngrid 201) | lattice `../harmonics/genesis/fel.lat`; `td.in`, `td201.in`: step lambda_u/16 (v1) |
| Fig. 4 (period averaging in 1D, steady state) | `fel1d/scan.py` (uses `fel1d.py`) | numpy, scipy; writes `scan.txt` |
| Fig. 5 (period averaging in 1D, short bunches) | `fel1d_td/` | see below |

Runs on the stretched grid (`../harmonics/fel.deck`, 122 radial nodes, offset orbit), all with
`numerics.backend=openmp`:
- cost: the deck as it is, with and without `bunch.axis_refine=1`, on two threads (`OMP_NUM_THREADS=2`);
- quiet start: `grid.dz=0.3125mm numerics.beam_dz_max=0.3125mm bunch.shot_noise=quiet` (and without the last entry
  for the comparison with shot noise);
- third harmonic with M = 3: `grid.m_max=3 grid.dzeta=0.22135nm` (lambda_r/48), at lambda_u/16 and /32.

Why the reference deck differs from `../harmonics/fel.deck` (centred orbit, uniform radial grid): see the header of
`fel_clean.deck` and the paper (Sec. V). A radial grid must not stretch where radiation with k_perp dr >~ 1 still has
to travel outwards.

## 1D time-dependent model (`fel1d_td/`, Fig. 5)

`fel1d_td.py` integrates the 1D FEL equations of a planar undulator in the Galilean variables of GEM-PIC
(s = z, zeta = z - ct; the forward field is fixed in zeta, the electrons slip back) in three forms that switch off
one approximation at a time: `avg_env` (averaged motion, field envelope on cells of one lambda_r), `unavg_env`
(unaveraged motion, same envelope) and `unavg_car` (unaveraged motion, carrier-resolved field on lambda_r/32).
Each run also records the energy balance of beam and field (`err`). Needs numpy and scipy; one case takes seconds
to a minute.

    python3 scan.py validate                          # long bunches: gain length and saturation vs 1D theory
    python3 scan.py scan 0.01 1,2,5,10,20,50,100      # rho, flat-top lengths in lambda_r (edges 2 lambda_r)
    python3 scan.py scan 0.03 0.5,1,2,5,10,20,50
    python3 scan.py scan 0.1 1,2,5,10,20 384          # 384 steps per period at rho = 0.1
    python3 fig_shortbunch.py                         # Fig. 5 and shortbunch_table.txt
    python3 lg_table.py                               # effective gain lengths of all cases

The Puffin comparison runs are not included.
