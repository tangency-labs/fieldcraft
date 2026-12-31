# Acceleration spectrum of an oscillator on a shaking base (results.psd_response)

The oscillator of `sdof-random-psd-miles`: m = 2.5 kg on a spring of 10 kN/m, f_n = 10.066 Hz, ζ = 0.02, on a base
that shakes along x with the flat one-sided acceleration spectrum S₀ = 4 (m/s²)²/Hz from 0.01 to 200 Hz. The mass's
absolute acceleration has the mean square π f_n S₀ (1 + 4ζ²)/(4ζ) and at f_n the spectral density S₀ (1 + 4ζ²)/(4ζ²); the
held node has the base's spectrum.

## Running it

```sh
cargo xtask oracle --case sdof-psd-response
cargo xtask oracle --bless sdof-psd-response   # only after the case passes
```
