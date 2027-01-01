# Sound beams

`solve.sound_beam` gives the ultrasound of a round transducer, focused or flat, when it is so strong that
the wave steepens on its way: a therapy transducer heating tissue behind water, a cleaning or welding
horn's beam in a bath, a probe's field in a water tank. Weak sound is its limit, so it does for the focus
of an inspection probe in water too.

| | |
|---|---|
| **Commands** | `solve.sound_beam` |
| **Step procedure** | none: it takes no mesh, no material and no step, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | The KZK equation, harmonic by harmonic: Strang splitting, finite volumes in the radius with an L-stable implicit step along the beam, Runge–Kutta for the steepening |
| **Verified by** | `crates/solver/tests/sound_beam.rs`: the axis of a focused disc, a Gaussian beam and its second harmonic, an interface and an absorbing layer; `crates/solver/src/sound_beam.rs`: Fubini's plane wave |

## Synopsis

A 1 MHz bowl of 20 mm radius that focuses 80 mm away, through 30 mm of water into tissue:

```json
{"command": "solve.sound_beam", "params": {
  "frequency": "1 MHz", "pressure": "200 kPa", "radius": "20 mm", "focal_length": "80 mm",
  "layers": [
    {"thickness": "30 mm", "density": "998 kg/m³", "sound_speed": "1482 m/s",
     "b_over_a": 5, "absorption": "0.025 1/m"},
    {"density": "1050 kg/m³", "sound_speed": "1540 m/s",
     "b_over_a": 6.5, "absorption": "5 1/m", "absorption_power": 1.1}],
  "depth": "100 mm"
}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `frequency` | above 0 | — | the transducer's |
| `pressure` | above 0 | — | the amplitude of the pressure at the transducer |
| `radius` | above 0 | — | a, the transducer's |
| `focal_length` | above 0 | flat | F, of its lens or bowl |
| `profile` | `uniform` or `gaussian` | `uniform` | the same pressure all over the source, or e^(−(r/a)²) of it |
| `layers` | 1 to 50 rows | — | the fluids along the beam, the nearest first (below) |
| `depth` | above 0 | — | how far to follow the beam |
| `harmonics` | 1 to 256 | 16 | they carry the steepened wave; 1 is the linear beam |
| `stations` | 1 to 2000 | 40 | even depths on the axis that the reply lists |
| `width` | 1.5 a and above | follows the beam | the radius of the grid |
| `radial_points` | 4 and above | follows the focus | the grid's radii across the source |
| `steps` | 1 and above | follows the focus | full steps along the depth |
| `threads` | | | as for the other solvers |

| Of a layer | Default | Meaning |
|---|---|---|
| `thickness` | goes on | along the beam; only the last may be without |
| `density`, `sound_speed` | — | the fluid's ρ and c |
| `b_over_a` | 0 | the parameter of nonlinearity B/A: about 5 for water, 6 to 11 for tissues |
| `absorption` | 0 | how fast the pressure fades at the source's frequency, in nepers per length: 1 dB is 0.1151 Np, so 0.5 dB/cm is 5.8 1/m |
| `absorption_power` | 2 | y: the absorption grows as the frequency to the power y |

## Results

| Field | Meaning |
|---|---|
| `compression`, `rarefaction` | the highest and the lowest pressure on the axis, each with its `depth`. In a steepened wave the first is the larger and is nearer the focus |
| `heating` | the most heat left per volume on the axis, with its `depth` |
| `focus` | the `length` and `width` round the highest compression over which the compression is at least half of it (−6 dB); null where the grid ends first |
| `stations` | along the axis: `depth`, `compression`, `rarefaction`, `intensity` (the mean over time), `heating`, the amplitudes of the `harmonics`, and the `power` that the whole beam carries through that depth |
| `across` | across the beam at the depth of the highest compression, by the `radius`: each row has `radius`, `compression`, `rarefaction`, `intensity` and `heating` only (no `harmonics` or `power`) |
| `waveform` | the pressure there over one period, at even times |
| `source_power` | the power that leaves the source |
| `ka`, `gain` | the source's radius times the wavenumber, and the focusing gain ka²/(2F) of a weak beam |

## Theory

In the time t′ = t − z/c that moves along with the wave, a directional beam follows the KZK equation
(Zabolotskaya and Khokhlov 1969, Kuznetsov 1971)

```text
∂²p/∂z∂t′ = (c/2) ∇⊥²p + β/(2ρc³) ∂²p²/∂t′² + absorption,     β = 1 + B/(2A)
```

It spreads, it steepens because its crests travel faster than its troughs, and it fades. With
p = Re Σ pₙ e^{inωt′} each harmonic is spread by −(i/(2nk))∇⊥² and fades by α₁nʸ, and the steepening
mixes them, each fed by the pairs whose orders add up to it or differ by it (Aanonsen and others 1984).

**The steps.** Each takes half of the steepening, the spreading and the absorption, and the other half
(Strang 1968). The spreading is implicit and damps what the grid cannot follow (Alexander 1977), as the
rim of a uniform disc asks for. Near the source the steps are shorter.

**The grid.** Its radii and steps are chosen so that each turns the phase of the first harmonic at the focus
by an error of about 0.001 radians. It is 4a wide and 4a more for every Rayleigh distance ka²/2 of depth, and its
outer quarter fades what gets there. Past twice the focal length, where the beam has opened wider than its
source, the first 4a grow as (z/F − 1). Where the outer quarter takes more than 5 % of the source's power
a warning says so: give a larger `width`.

**The source** is a disc at z = 0. A `uniform` one ends at `radius` a. A `gaussian` one does not: a is where its pressure is
1/e of the one on the axis, and e^(−2), 13.5 %, of its power comes from beyond. A focus is the phase e^{ikr²/(2F)} on it, k that of the first layer: a
second one with another speed of sound moves the focus, as it does in fact.

**An interface** is flat and met head on: 2Z₂/(Z₁ + Z₂) of the pressure passes, Z = ρc.

**Heat.** A harmonic of intensity Iₙ = |pₙ|²/(2ρc) leaves 2αₙIₙ per volume. The higher ones are absorbed
faster, so a steepened wave heats more, and in a smaller spot, than a weak one of the same power.

## Limitations

- The equation is that of directional beams: a source many wavelengths wide (ka well above 1), depths beyond
  about (a/2)(ka)^(1/3), and half-aperture angles, asin(a/F), to about 16°. The reply warns outside these, of the depth
  for the highest pressure alone: a station nearer than that is given without a word.
  A deeper bowl has its focus somewhat off the place and the pressure given here.
- A shock needs many harmonics, and an absorption to thicken it. With more than one harmonic the
  reply warns when the highest amplitude of the last on the axis comes to over 1 % of the first's, each at its own
  depth. That is no proof that there are enough: solve again with more. A wave that has broken many times over is refused.
- An absorption that does not grow as the square of the frequency comes with a slight change of the speed of
  sound with the frequency, which is left out.
- No echoes, no standing waves, no bubbles, no bone or other solid, and no streaming. The layers are flat and
  square to the beam.
- The beam is round: no rectangular probe, no array, no steering.
- It computes a field for a design. It is no substitute for the measurement of a device that is used on people.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/sound_beam.rs` | `SOUND_BEAM` spec, `run` |
| `crates/solver/src/sound_beam.rs` | `solve_sound_beam`, `BeamInput`, `BeamLayer`, `BeamResult` |

## References

- E. A. Zabolotskaya, R. V. Khokhlov. *Quasi-plane waves in the nonlinear acoustics of confined beams.* Sov. Phys. Acoust. 15:35–40, 1969.
- V. P. Kuznetsov. *Equations of nonlinear acoustics.* Sov. Phys. Acoust. 16:467–470, 1971.
- S. I. Aanonsen, T. Barkve, J. Naze Tjøtta, S. Tjøtta. *Distortion and harmonic generation in the nearfield of a finite amplitude sound beam.* J. Acoust. Soc. Am. 75:749–768, 1984.
- B. G. Lucas, T. G. Muir. *The field of a focusing source.* J. Acoust. Soc. Am. 72:1289–1296, 1982.
- J. Naze Tjøtta, S. Tjøtta. *An analytical model for the nearfield of a baffled piston transducer.* J. Acoust. Soc. Am. 68:334–339, 1980.
- J. Naze Tjøtta, S. Tjøtta, E. H. Vefring. *Effects of focusing on the nonlinear interaction between two collinear finite amplitude sound beams.* J. Acoust. Soc. Am. 89:1017–1027, 1991.
- E. Fubini. *Anomalie nella propagazione di onde acustiche di grande ampiezza.* Alta Frequenza 4:530–581, 1935.
- G. Strang. *On the construction and comparison of difference schemes.* SIAM J. Numer. Anal. 5:506–517, 1968.
- R. Alexander. *Diagonally implicit Runge–Kutta methods for stiff O.D.E.'s.* SIAM J. Numer. Anal. 14:1006–1021, 1977.
