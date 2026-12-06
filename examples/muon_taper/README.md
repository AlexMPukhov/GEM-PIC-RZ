# A muon held in a wake bucket by a falling plasma density

A driver that moves with c makes a wake that moves with c. A heavy, slow witness (a muon of 500 MeV has γ = 5.7)
falls back in the wake by

    ξ(z) − ξ₀ = ∫₀ᶻ (1/β − 1) dz′  ≈  (1/(2a)) (1/γ₀ − 1/γ(z))      for γ(z) = γ₀ + a z,

ξ = distance behind the driver. At uniform density it crosses a plasma period every few centimetres and gains
nothing. The wake phase at the witness is k_p(z) ξ(z) (every plasma layer oscillates with its own ω_p after the
driver has passed), so the witness stays at one phase if the density falls as

    n(z) = n₀ (ξ₀ / ξ(z))².

This is the control of the wake phase by the density profile of A. Pukhov and I. Kostyukov, Phys. Rev. E 77,
025401(R) (2008), applied to a driver at c and a slow witness. The lever is the distance ξ₀: the further behind
the driver, the smaller the relative density change that is needed for a given slip.

Set-up (the numbers of a 2023 proposal for muon acceleration; the choices marked * are made here for the
demonstration and are easy to change in `make_deck.sh`):

| | |
|---|---|
| plasma | n₀ = 10¹⁵ cm⁻³ at z = 0 (c/ω_p = 168 µm, λ_p = 1.056 mm, m c ω_p / e = 3.04 GV/m) |
| driver | electrons, 1 GeV, 5 nC, σ_z = 70.4 µm (8.5 kA peak), σ_r = 168 µm = c/ω_p *, ε_n = 50 µm * |
| witness | µ⁻, 500 MeV, test bunch (1 fC), σ_z = 17 µm, σ_r = 34 µm, ε_n = 1 µm * |
| start phase * | ξ₀ = 4.85 mm: 5th bucket, between the zero of E_z and its accelerating peak (accelerating and focusing; the field grows towards the back, which makes the phase stable) |
| design gradient * | e E_z = 0.5 GV/m, i.e. a = 4.73 m⁻¹ |
| grid | m = 0, dζ = 8.4 µm, dr = 16.8 µm (c/ω_p / 20 and / 10), r_max = 1.34 mm, steps of 2 mm, window 16–26 mm |

```
sh run.sh ../../build/gempic_rz 8      # all runs below, 8 threads each; numbers.txt and the three figures
sh make_deck.sh taper > taper.deck     # one deck; parameters as environment variables (see the script)
python3 plot.py taper.deck uniform.deck
```

A 30 cm run takes 40 s on 8 cores, a 1 m run 3.5 minutes.

## 30 cm: taper against uniform density

![taper against uniform density](muon_taper.png)

| run | energy at 30 cm | macroparticles left (of 4000) | ξ at 30 cm |
|---|---|---|---|
| taper, n falls to 0.32 n₀ | 500 → **659.2 MeV** (design 650) | 3998 | 8381 µm (design 8578) |
| uniform density | 510 MeV (maximum 521 MeV at 2.4 cm) | 221 | 9382 µm |
| taper, rigid driver (100 GeV) | 654.1 MeV | 3997 | 8376 µm |
| π⁻ with decay in its own taper (n falls to 0.20 n₀) | 641.6 MeV | 3961; charge 0.9828 of 1 (decay 0.75 %) | 10598 µm (design 10812) |

Convergence of the taper run (`muon_taper_convergence.png`): 659.2 MeV; 652.7 MeV with steps of 1 mm and 4
passes per slice; 656.0 MeV with half the cells in ζ and r. The energy gain is 156 ± 3 MeV.

What the run shows against the simple formula:

1. **The kinematics is exact.** ξ(z) of the witness equals ξ₀ + ∫(1/β − 1) dz with its own measured energy within
   0.8 µm of 3.5 mm. Use 1/β − 1, not 1/(2γ²): at γ = 5.7 they differ by 2.3 %, which is about 0.1 mm or a third of a
   radian of wake phase over 30 cm.
2. **The energy does not follow γ₀ + a z, and it does not have to.** The field of the wake changes along the
   taper: the accelerating peak of the bucket is 1.3–2 GV/m at the start and 0.6–0.8 GV/m at 0.32 n₀ (it scales
   roughly with √n for a given driver). The witness gains 0.8 GV/m at first and 0.35 GV/m at the end. Because it
   sits where the field grows towards the back, it regulates itself: ahead of the design energy it slips less,
   moves towards the zero of the field and gains less. It ends 197 µm (2.3 %) in front of the design position and
   stays between about 20° and 120° of its bucket. The profile sets the mean gradient; the phase follows.
3. **Uniform density:** the muon gains 21 MeV in the first 2.4 cm, then crosses the buckets (one per 7 cm); 94 %
   of the bunch is lost in the defocusing phases.
4. **The driver evolves.** The 1 GeV driver pinches from 168 to about 100 µm within 10 cm and loses 164 MeV per
   particle in 30 cm; the wake first grows, then falls with the density. The witness follows it as well as that of
   a rigid driver (659 against 654 MeV). At uniform density there is no matched emittance for this driver: with
   ε_n = 800 µm and more it diffracts (wake 1.4 → 0.6 GV/m within 30 cm), below it pinches into the blowout regime
   (peak fields above 5 GV/m in the first buckets), and after 20 cm the buckets beyond the third are no longer
   regular.
5. **The wake is not linear** (0.4–0.5 of m c ω_p / e): its period at n₀ is 1075 µm instead of 1056 µm, and the
   on-axis field carries spikes. The bucket number and the start phase were therefore read from a uniform run, not
   from k_p ξ.

## 1 m: how far it goes

![1 m](muon_taper_1m.png)

| run | result |
|---|---|
| 5th bucket, 0.5 GV/m (n falls to 0.13 n₀) | 811.7 MeV at 0.8 m with 3952 of 4000; then the peak field of the bucket (≈ 0.5 GV/m) no longer exceeds the design gradient, the witness falls out and is lost before 1 m |
| 8th bucket (ξ₀ = 8.0 mm), 0.35 GV/m (n falls to 0.20 n₀) | **782.9 MeV at 1 m** with 3869 of 4000 (design 850 MeV); still in its bucket |

The driver has 654 MeV (first run) and 564 MeV (second) per particle left at 1 m.

A constant design gradient cannot be held for long, because the field falls with the density. With a peak field
∝ √n ∝ 1/ξ the two equations dγ/dz = a₀ ξ₀/ξ and dξ/dz ≈ 1/(2γ²) give

    1/γ₀ − 1/γ = 2 a₀ ξ₀ ln(ξ/ξ₀),

so doubling γ needs ln(ξ/ξ₀) = 1/(4 a₀ ξ₀ γ₀): for a₀ = 4.73 m⁻¹ (0.5 GV/m at the start) the density has to fall
by a factor 45 from the 5th bucket (ξ₀ = 4.85 mm) and by 10 from the 8th (8 mm); from the first bucket
(0.5 mm) it cannot be done. This is an estimate from the two formulas above, not a simulation result. A higher
injection energy helps with γ₀² in the slip.

## Not done here

- **Matched or realistic driver, bucket and gradient:** the starred choices above. The 2023 numbers do not fix
  them.
- **Witness with charge** (beam loading), a realistic muon emittance, and the capture of a broad muon or pion
  spectrum.
- **π → µ ν:** these runs use `decay_products = off`: `decay = on` only removes the weight of the decayed pions
  (the code can follow the muons, README of the code, "Muons, pions and other heavy bunch particles").
- **Modes m ≥ 1** (hosing of the driver, offsets); these runs are axisymmetric.
- **A proton driver (AWAKE) with pions over 10 m.** Not run. Rough cost from the cell count of these runs
  (0.24 s per step for 2000 × 80 cells on 8 cores): a 30 cm window at λ_p/20 with r_max = 3 mm at 7 × 10¹⁴ cm⁻³
  is about 5000 × 150 cells, 1000–5000 steps for 10 m, i.e. 0.5–3 hours on 8 cores for m = 0 with the bunch
  macroparticles on top; the self-modulation of the proton bunch has to be resolved and checked first.
