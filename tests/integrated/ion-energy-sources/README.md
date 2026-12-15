# Ion-energy recovery sources

Five `hermes-3` runs check exponential relaxation of deficient raw density,
pressure and ion energy; globally reduced particle/energy source accounting;
quasineutral recovery particles; serial/MPI and diagnostic independence; and
positive total energy with a negative thermal margin. Moving-ion runs also
check the optional collision-frequency ceiling and reciprocal rates.

```sh
python tests/integrated/ion-energy-sources/runtest --exe build/hermes-3
```

The restoring sources add energy and particles; these are accounted explicitly.
Individual pressure-cooling, particle mixing and source-transfer properties
remain covered by the unit tests. Requires xhermes.
