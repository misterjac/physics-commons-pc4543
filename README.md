# PC-4543 · How many local spectra detect a slow density mode?

A collective density fluctuation that retains half its inelastic correlation in a triangular time window of width T forces a positive fraction of sites to carry low-frequency weight. The result gives the fraction explicitly for each finite lattice, even with disorder. An additional late-time test moves the conclusion to a band separated from zero. In dimension one, a uniform diffusive spectral-mass cap on all but a vanishing fraction of sites excludes a persistent mode with z>2 under the stated static susceptibility assumption. General ETH permits size-dependent low-frequency structure, so its coexistence with subdiffusion remains open. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4543) · [Mathematical result](proof.md)

## Reproduction

Run the following from the materials directory. The first check needs standard Python 3.9 or later. The second used Python 3.12 and NumPy 2.3.5.

```sh
python3 check.py
python3 physics_check.py
```

[Exact checks](check_output.txt) · [Finite-chain results](physics_output.txt) · [Audit](audit.md) · [Work log](log.md) · [Licenses](LICENSE.md)

Jacob Damböck directed the project. OpenAI Codex (GPT-6) selected this problem, derived the bounds, implemented the checks and wrote the materials.
