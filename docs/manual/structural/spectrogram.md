# Spectrogram of a history

`results.spectrogram` shows how the frequencies in a quantity a solved step keeps over time change along
the record, and when each one arrives: the modes that die out after an impact, a vortex street that
settles, or a dispersive wave whose frequencies travel at different speeds. For one spectrum of the whole
record use [`results.spectrum`](spectrum.md).

| | |
|---|---|
| **Command** | `results.spectrogram`, after `solve.explicit`, `solve.implicit_dynamic`, `solve.heat` or a finite-volume `solve.fluid` |
| **Method** | Morlet wavelet transform, or short-time Fourier transform with a Hann window, at the samples' own times |
| **Verified by** | `crates/engine/src/cmd/spectrogram.rs` |

## Synopsis

```json
{"command": "results.spectrogram", "params": {"step": "Impact",
  "y": {"history_node": 21, "quantity": "displacement_z"},
  "at_rest": true, "omega0": 20, "distance": "500 mm", "path": "burst.csv"}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the step shown | a solved step |
| `y` | a series of `results.xy` | required | as for [`results.spectrum`](spectrum.md) |
| `method` | `wavelet`, `fourier` | `wavelet` | the window: a number of periods, or one length |
| `omega0` | 5 to 100 | 6 | the wavelet's ω₀: larger tells frequencies apart better and times worse |
| `window` | a time | required for `fourier` | the Hann window's length |
| `frequencies` | 1 to 200 | 40 | how many, in even ratios (wavelet) or steps (Fourier) |
| `min_frequency`, `max_frequency` | frequencies | what the record and the window show | the range |
| `from`, `to` | times | the whole record | the part of the record to use |
| `at_rest` | flag | false | the quantity is zero before the record starts |
| `distance`, `departure` | a length, a time | none, 0 | the path from the source and when the wave left it: gives group velocities |
| `map`, `times` | flag, 2 to 200 | false, 100 | reply the amplitude at every time and frequency |
| `path` | file | none | write the map as a CSV of time, frequency and amplitude |

## Output

| Reply | Meaning |
|---|---|
| `x`, `y` | the frequencies, and the time at which the amplitude of each is largest |
| `amplitude` | that amplitude, in the quantity's unit |
| `group_velocity` | with `distance`: distance / (arrival − departure) |
| `largest` | the largest amplitude, with its frequency and time |
| `lowest_frequency`, `highest_frequency` | the range the record and the window show |
| `map` | with `map`: `times`, and `amplitudes` by frequency and then time, null near the ends |

**The ends of the record.** Where the window sticks out of the record the amplitude shows the end and not
the quantity, so nothing is given: within √2 standard deviations of the wavelet's Gaussian (its cone of
influence, Torrence & Compo 1998), or half the Hann window. A model hit at time zero did nothing before:
`at_rest` says so, and its first arrivals are read too.

**Time against frequency.** No window is sharp in both. The wavelet's Gaussian has the standard deviation
ω₀/(2πf) in time and f/ω₀ in frequency. Where the content of a pulse falls off steeply within that band the
arrival is pulled towards the stronger side: raise `omega0` until the arrivals settle.

## Theory

```text
A(t, f) = 2 |Σ g(tᵢ − t) Δᵢ yᵢ e^(−2πi f tᵢ)| / Σ g(tᵢ − t) Δᵢ
```

with Δᵢ half the time between the neighbouring samples, the mean of the record taken off y, and g the window. A steady sine of
amplitude a gives a. With a Gaussian g this is the Morlet transform, normalised by amplitude; with a
Hann g the short-time Fourier transform (Gabor 1946; Harris 1978). With `at_rest` the sum below the line is
the window's whole integral and no mean is taken off.

The lowest frequency is the one whose window just fits in the record (for the Hann window, two periods in
its length); the highest keeps the image of a sine beyond the Nyquist frequency out of the window's band.

A packet of waves of frequency f passes when A(t, f) is largest, so over a distance d from the source it
gives the group velocity d/t (Kishimoto et al. 1995).

## Verification

| Case | Reference | Accepted | Test |
|---|---|---|---|
| A chirp, both windows | each frequency arrives when the chirp has it | 10⁻⁴ s in 2 s | `a_chirp_arrives_at_its_frequencies` |
| The same, wavelet | the amplitude (1 + (2πcσ²)²)^(−1/4) | 10⁻⁵ | `a_chirp_arrives_at_its_frequencies` |
| A sine about a mean at uneven times | its amplitude at every time | 10⁻³ | `a_steady_sine_has_its_amplitude_throughout` |
| A pulse with the dispersion of a thin plate's bending wave | the group velocity 2√(aω) | 2 % | `a_bending_pulse_gives_its_group_velocity` |
| A cantilever ringing under a step load | its first natural frequency, and the amplitude of its spectrum | 15 % (the frequencies listed are 11 % apart) | `a_ringing_cantilever_keeps_its_first_mode` |

## Limitations

- One series a call and one arrival per frequency: with echoes in the record, leave them out with `to`.
- At most 100 000 samples, 200 frequencies and 200 times.
- The app plots the arrivals and amplitudes against frequency; the map itself is in the reply and the CSV.
- No reassigned spectrogram and no Wigner–Ville distribution yet.

## References

- C. Torrence, G. P. Compo. *A practical guide to wavelet analysis.* Bulletin of the American
  Meteorological Society 79(1):61–78, 1998.
- K. Kishimoto, H. Inoue, M. Hamada, T. Shibuya. *Time frequency analysis of dispersive waves by means of
  wavelet transform.* Journal of Applied Mechanics 62(4):841–846, 1995.
- D. Gabor. *Theory of communication.* Journal of the IEE 93(26):429–457, 1946.
- F. J. Harris. *On the use of windows for harmonic analysis with the discrete Fourier transform.*
  Proceedings of the IEEE 66(1):51–83, 1978.
