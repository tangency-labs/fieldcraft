# Spectrum of a history

`results.spectrum` gives the frequency content of a quantity a solved step keeps over time: the
frequencies a structure rings at after an impact, or a wake's shedding frequency from the lift on a
body. It reads what `results.xy` plots against time.

| | |
|---|---|
| **Command** | `results.spectrum`, after `solve.explicit`, `solve.implicit_dynamic`, `solve.heat` or a finite-volume `solve.fluid` |
| **Method** | The sinusoid that fits the windowed samples best at each frequency, at their own times |
| **Verified by** | `crates/engine/src/cmd/history_spectrum.rs`, oracle `ringing-oscillator-spectrum` |

## Synopsis

```json
{"command": "results.spectrum", "params": {"step": "Shake",
  "y": {"history_node": 21, "quantity": "displacement_z"}, "from": 0.05}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the step shown | a solved step |
| `y` | a series of `results.xy` | required | `{"history_node", "quantity"}`, `{"energy"}`, `{"history"}` (with `wall` on a finite-volume step), `{"probe", "field"}` or `{"field", "node"}` |
| `window` | `hann`, `none` | `hann` | the weight over the record |
| `from`, `to` | times | the whole record | the part of the record to use |
| `max_frequency` | above 0 | what the samples can show | the highest frequency to list |
| `path` | file | none | also write a CSV |

**Window.** A record that does not hold whole periods leaks each frequency into the others. The Hann
window keeps that low, and suits nearly every record. Use `none` for a record of whole periods.

## Output

| Reply | Meaning |
|---|---|
| `x`, `y` | the frequencies and the amplitude of the sine at each, in the quantity's unit |
| `peaks` | up to ten peaks, the largest first, placed between the frequencies; at least 2.7 % of the largest with the Hann window and 22 % without one, the height of its side lobes (Harris 1978) |
| `mean` | the mean, taken off before the transform (weighted by the window) |
| `resolution` | the step between the frequencies, one over the record's length |
| `highest_frequency` | half of one over the widest gap between samples |
| `samples` | the number of samples used |

Two peaks closer than about two resolutions merge with the Hann window: solve for longer to part them.
Content above `highest_frequency` folds back below it and looks like a lower frequency. Keep the
history at least ten times a period.

## Theory

With wᵢ the window (Harris 1978) times half the time between the neighbouring samples, the amplitude at f
is √(a² + b²) of the sinusoid that fits the samples best together with an offset (Zechmeister & Kürster
2009):

```text
min over a, b, c of Σ wᵢ (yᵢ − a cos 2πf tᵢ − b sin 2πf tᵢ − c)²
```

Over whole periods without a window that is the Fourier coefficient 2 |Σ wᵢ yᵢ e^(−2πi f tᵢ)| / Σ wᵢ. A sine
of amplitude a gives a at its frequency with either window and at any phase, with only one period in the
record too. Nothing is resampled: an explicit step's uneven increments enter through their weights. The
frequencies stay below `highest_frequency`, at which the samples no longer show a sine's full amplitude.

## Verification

| Case | Reference | Accepted | Test |
|---|---|---|---|
| Two sines at uneven times, both windows | their amplitudes and frequencies | 10⁻² | `sines_sampled_unevenly_come_back` |
| One period in the record, and a sine near the highest frequency, at three phases and with both windows | their amplitude | 10⁻⁹ | `the_lowest_and_highest_frequencies_have_their_amplitude` |
| A sine between two of the frequencies | its frequency and amplitude | 10⁻³ | `a_peak_between_two_frequencies_is_placed` |
| An undamped oscillator under a step load | its natural frequency, and the static deflection as amplitude | 2·10⁻⁴, 10⁻⁶ | oracle `ringing-oscillator-spectrum` |
| A cantilever ringing under a step load | its first natural frequency, and the static deflection as amplitude | 1 %, 5 % | `a_ringing_cantilever_shows_its_first_mode` |

## Limitations

- One series a call, as an amplitude: no phase and no power spectral density.
- At most 100 000 samples and 5000 frequencies.
- A lattice Boltzmann step's forces and probes are not series of `results.xy`, so they have no spectrum yet.

## References

- F. J. Harris. *On the use of windows for harmonic analysis with the discrete Fourier transform.*
  Proceedings of the IEEE 66(1):51–83, 1978.
- M. Zechmeister, M. Kürster. *The generalised Lomb–Scargle periodogram.* Astronomy & Astrophysics
  496:577–584, 2009.
