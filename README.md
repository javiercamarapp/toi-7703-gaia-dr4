# TOI-7703.01: is it a planet or two stars?

NASA's TESS mission lists TOI-7703.01 as a **planet candidate**. The TESS Ten Thousand catalogue lists the same star (TIC 88507544) as an **eclipsing binary**, two stars passing in front of each other. This repository tests both readings with public TESS and Gaia DR4 data.

**Short answer:** the data favour the planet reading. The object that transits is about the size of Jupiter and weighs **less than about 4 Jupiters (95%)**. It is **not a confirmed planet**, and no astronomer has reviewed this work yet.

![Gaia velocities against the swing a star would cause](figures/velocities.png)

## The evidence in four steps

**1. The dips are all equal.** With two different stars, one dip would normally be deeper than the next. Over seven TESS sectors, alternate dips are 2.408 ± 0.017 % and 2.403 ± 0.018 % deep.

**2. The dip has the wrong shape for two stars.** It has steep sides and a flat floor, as a small dark object makes. The best model with two similar stars fits far worse (delta chi2 of about 3,700).

![Shape of the transit](figures/transit.png)

**3. Nothing glows when it goes behind.** A star would dim the light a second time, half an orbit later. We measure -78 ± 96 parts per million, which is consistent with zero.

**4. The star does not wobble.** The smallest star, about 80 Jupiters, would swing its host by about 14 km/s. The 88 valid Gaia velocities give **K = -0.06 ± 0.39 km/s**: no signal.

| Host mass (Suns) | Upper limit, 95% | Upper limit, 99.73% |
|---|---|---|
| 0.70 | 3.6 Jupiters | 5.6 |
| **0.76** (adopted) | **3.8** | **5.9** |
| 0.85 | 4.1 | 6.4 |
| 0.90 | 4.3 | 6.6 |

The catalogue period, 4.3047 days, is twice the TESS one, 2.1523 days. Both of its eclipses fall on our transits, so it appears to be the same signal counted every other time.

## What this does not show

- It does not confirm a planet. We have an upper limit, not a measured mass.
- The limit assumes a circular orbit around the star we see.
- The false-positive probability is below 0.1 % with the Gaia velocities and 3 to 5 % at enlarged errors without them. Two inputs were our own approximations, so this is not a formal validation.
- We have not seen the results of the Keck spectrum or of the two ground-based transits listed on ExoFOP.

## What is new and what is not

- **Not ours:** the candidate, which was already on the TESS list and in Salinas et al. (2025).
- **Published first by others:** a nearly identical mass limit, 3.85 Jupiters, on 15 December 2026, as one row marked "not verified" in [munimtechnologies/gaia-orbit-transits](https://github.com/munimtechnologies/gaia-orbit-transits). We found it after finishing.
- **Added here:** an independent check of that limit, joined with the transit tests, the published image and the comparison with the binary catalogue.

## Repeat it

The main number takes one short script and one file:

```
pip install -r requirements.txt
python3 codigo/00_quick_fit.py datos/gaia/gaia_velocidades_TOI-7703.csv
```

It should print `88 velocities, K = -0.055 +/- 0.387 km/s`.

| Where | What |
|---|---|
| [PROCESS.md](PROCESS.md) | How the work went, including what we got wrong |
| [METHODS.md](METHODS.md) | Every number, with its script and its limits |
| [evidence.pdf](evidence.pdf) | Three-page summary |
| `codigo/` | The code, numbered in order (comments in Spanish) |
| `datos/` | Gaia velocities, TESS light curves and the catalogue row |

## Found a mistake?

Please open an issue. If you follow up this star, I would like to hear from you.

## Credits

**Javier Eduardo Cámara Porte Petit.** The code, analysis and text were made with AI tools (Claude).

This work uses data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); from NASA's TESS mission, obtained from MAST; and from ExoFOP. Catalogue row: Kostov et al. (2025), ApJS 279, 50. The follow-up data on ExoFOP belong to the teams that took them, and only their public status is described here.
