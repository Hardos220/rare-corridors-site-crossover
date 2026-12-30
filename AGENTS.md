# Working guide

This repository is dedicated to the site rare-corridor crossover between the
honeycomb host H and the triangular matching host T.

- Preserve the factor 3 converting the primitive T longitudinal step.
- Use the site matching graph for T; ordinary planar duality belongs to the
  bond calculations.
- Keep Level A/B/C rigorous finite-object and plane claims separate from Level
  D finite-width/Monte-Carlo estimates and Level E extrapolations.
- Treat `results/followup_a100` as evidence and restart input. Do not overwrite
  an existing experiment; create a new path for new output.
- `site-finite-box-v1` outputs are excluded from the proof chain.
- The `.lake` directory and two `.pkl` compiler caches are generated state and
  are intentionally absent.
- `EX12797` is a separate project and is intentionally absent.

Useful commands from the repository root:

```bash
python -m unittest discover -s analysis -p test_followup.py
python -m unittest discover -s analysis -p test_site_certify.py
python -m unittest discover -s analysis -p test_algorithm_upgrades.py
python analysis/site_h595_certificate.py --help
python analysis/site_h596_certificate.py --help
git lfs pull
```
