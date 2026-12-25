# Spectrum of an oscillator ringing under a step load (results.spectrum)

A mass m = 1 t on a spring k = 100 N/mm, at rest, pushed from t = 0 on by F = 1 N. It rings undamped about F/k at
ω_n = 10 rad/s for 5 s, about 7.96 periods, so the frequency lies between two of the spectrum's. Average acceleration
in increments of 2 ms, the displacement kept at each, and the default Hann window.

## Running it

```sh
cargo xtask oracle --case ringing-oscillator-spectrum
cargo xtask oracle --bless ringing-oscillator-spectrum   # only after the case passes
```
