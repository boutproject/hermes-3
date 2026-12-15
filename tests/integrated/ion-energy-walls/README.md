# Ion-energy walls and targets

Uses `hermes-3` on a small two-ion mesh with core and open-field-line regions.
Five default cases check the three core controls together, uniform core
pressure potential, zero net/AC wall currents, summed wall work and X/Y MPI
agreement. Nonuniform/nonorthogonal geometry checks closure of the complete
normal chi flux. Open and closed diamagnetic targets check charge-weighted
particle flux, corner bookkeeping and shifted-metric export. A checkpoint
restart exercises the evolved wall state. Every case checks energy/particle
ledgers and diamagnetic summation by parts.

```sh
python tests/integrated/ion-energy-walls/runtest --exe build/hermes-3
```

This combines the topology-specific coverage of `radial-wall-boundary` and
`core-hybrid-diamagnetic`. Use `--extended` to also check each core control
separately and unshifted closed targets. Fine-grained recovery, fixed/free/no-slip
wall properties, no-core fallback and solver stopping are retained in C++ unit
tests. Requires xhermes.
