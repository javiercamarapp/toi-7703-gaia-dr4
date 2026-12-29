# TOI-7703.01 (TIC 88507544): methods note, 29 December 2026
Author: Javier Eduardo Cámara Porte Petit. Done with AI tools. No astronomer has reviewed it. This is a planet candidate, not a confirmed or officially validated planet. The candidate itself is not new (TOI list; Salinas et al. 2025, period 2.154 d).

## Data
- TESS light curves (TESS-SPOC sectors 4 and 31; SPOC 2-minute sectors 97, 105 to 108; QLP 4 and 31), `datos/tess/`.
- Gaia DR4 epoch radial velocities, 89 rows, source 5059239035357006336, `datos/gaia/`. One row (-657 km/s) is flagged invalid by Gaia and is not used.
- Star, from the TIC values in the TESS headers: Teff 4737 K, R = 0.780 +- 0.054 Rsun, mass 0.76 +- 0.09 Msun, distance 198 pc (TIC v8.2, as listed on ExoFOP).

- ExoFOP-TESS page of the target, Gemini/Zorro 832 nm image and contrast curve, and table 3 of Kostov et al. 2025, all downloaded on 29 December 2026.

## Transits
P = 2.1523213 d, T0 = BJD(TDB) 2460934.3192. 68 complete transits in PDCSAP, 69 in SAP.
- Odd and even depths (raw SAP, crowding corrected, no transit model): 2.408 +- 0.017 % and 2.403 +- 0.018 %. Secondary at phase 0.5: -78 +- 96 ppm. (`12_segundo_metodo.py`)
- batman fit: Rp/R* = 0.144 to 0.1445 depending on data and priors, so Rp = 1.09 to 1.10 +- 0.08 RJup, dominated by the stellar radius. (`06`, `11`)
- Two similar stars at 4.3046 d fit worse by delta chi2 ~3700. (`06`)
- The eclipsed star supplies at least ~76 % of the light (3 sigma). Neighbours in the aperture add 0.1 to 1.0 % of the light, less than the depth. (`14`)
- An 80 to 120 MJup companion would give ellipsoidal (207 to 310 ppm) and beaming (192 to 288 ppm) signals. Measured in SAP: -47 +- 22 and 22 +- 30 ppm. Injected signals are recovered. (`15`)

## Radial velocities
- `obs_time_rv` is taken as BJD(TCB) - 2455197.5. The zero point was checked against the Earth's position: the file's light-travel times agree to 0.4 s and velocities to 0.04 km/s (`16`). The check cannot tell TCB from TDB (~20 s, irrelevant here). Dates run from 2014-09-13 to 2019-11-17.
- Model: v = g - K sin(2 pi (t - T0)/P), circular, phase fixed by the transits, free zero point, plus a jitter term or an error scale (`10`). The acceptance rule was written before the dated visits arrived (`REGLA_velocidades.md`, in Spanish), and all five conditions were met.
- **Result: K = -0.055 +- 0.387 km/s (88 visits). No signal is detected, so this is an upper limit on the mass, not a measurement.**

**Limits quoted: flat prior on K >= 0, published errors (`19`).**
| Stellar mass | 95 % | 99.73 % |
|---|---|---|
| 0.70 Msun | 3.6 MJup | 5.6 |
| 0.76 | 3.8 | 5.9 |
| 0.85 | 4.1 | 6.4 |
| 0.90 | 4.3 | 6.6 |

So: below about 4 MJup at 95 %. A one-sided likelihood-ratio limit gives a lower number at 95 % (3.1 MJup at 0.76 Msun) and 5.9 at 3 sigma; the flat-prior figure is the more careful one and is the one to quote. At 4.3046 d the flat-prior limits are 7.1 and 10.7 MJup.
- 77 visits with a valid grvs flag: K = -0.053 +- 0.393 km/s. No trend (-0.07 +- 0.20 km/s per year). No significant free period between 0.6 and 1500 d. (`17`)

## Status and other teams (ExoFOP-TESS, page saved 29 December 2026)
- TESS disposition PC; TFOPWG disposition PC, "Active planet candidate" (6 March 2026). No confirmation, retirement, planet mass or radial-velocity measurement appears on the page.
- Follow-up by other teams, all posted there and, as far as we could find, unpublished: Hwd 0.32 m, R band, ingress, 13 March 2026 (user stockdale); Keck/HIRES spectrum, R = 50,000, 20 June 2026, listed as not appropriate for precise radial velocities (user crossfield); Brierfield 0.36 m, Ic band, full transit, 16 September 2026, with a nearby-eclipsing-binary check file (user radford); Gemini South/Zorro speckle imaging at 562 and 832 nm, 26 November 2026 (PI Howell, uploaded by user deveny). We have not seen the results of the spectrum or of the two ground-based light curves.
- **These data belong to those teams. TFOP policy asks that they be contacted, and invited as co-authors if the data are first used in a paper.**
- Radius on ExoFOP: 12.16 +- 0.85 Earth radii (1.08 +- 0.08 RJup), in agreement with ours.

## The catalogue entry at 4.30 d
Kostov et al. (2025, ApJS 279, 50, table 3) list TIC 88507544 as a new eclipsing binary: P = 4.304655 d, primary depth 25 and secondary depth 24 parts per thousand, secondary phase 0.50, 2 sectors available then, no comment. That period is twice ours, and both of its eclipse times fall on our 2.1523 d transits (within about 11 minutes). The two depths differ by one unit of the catalogue's rounding; ours are equal to 0.2 sigma. The catalogue entry is therefore the same signal at twice the period. The light curve strongly prefers the 2.1523 d reading (see Transits), which is what rules out two similar stars. The velocities alone do not: in a pair of twins the blended lines could show almost no net shift. For a dark companion at 4.30 d they give a limit of 10.7 MJup (99.73 %).

## Imaging
Gemini/Zorro, 832 nm: no companion is reported, and we see no separate source in the reconstructed image. The contrast curve is on ExoFOP and is not copied here, because it belongs to that team. Contrast 4.8 mag at 0.1 arcsec, 6.4 at 0.5 and 7.0 at 1.1 (20, 99 and 220 au at 198 pc). Companions closer than about 0.02 to 0.1 arcsec are not excluded by the image. Gaia DR3 RUWE is 1.03 (value in the Kostov table), which shows no sign of a close companion.

## False-positive probability
TRICERATOPS 1.1.0 (Giacalone et al. 2021), 1e6 draws per scenario, `20_falsa_alarma_gemini.py`. Now with TIC v8.2 magnitudes and distance (198.15 pc) and the Gemini 832 nm contrast curve (used in the TESS band, the closest the program offers). Two inputs are still ours and must be replaced by a specialist, because MAST, the Gaia archive and TRILEGAL could not be reached from the machine used:
1. Only the target star is in the field. Nearby false positives are therefore 0 **by assumption**, supported by the TIC contamination ratio (6.5e-5), the crowding values and centroid offsets below ~0.5 arcsec.
2. The background population is a simple disc model of our own (~2,400 stars per 0.1 square degree to T = 21), also run at three times that density.

With the real errors (349 ppm per 4-minute bin) the random draws do not converge between planet scenarios, although no eclipsing-binary scenario gets any weight. The errors were therefore enlarged, which weakens the light curve and makes the result more cautious:
| Errors enlarged by | FPP, light curve + image | FPP after removing stellar companions, which Gaia excludes | Earlier run, no image |
|---|---|---|---|
| 3 (two runs) | 2e-10 to 3e-9 | same | 2e-9 to 3e-8 |
| 4 | 0.027 | 3e-7 | 0.065 and 3e-6 |
| 6 (three runs, one with 3x background) | 0.031 to 0.048 | 3e-5 to 1e-4 | 0.076 to 0.11 and 3e-4 to 1e-3 |
| 10 | 0.042 | 9e-4 | 0.11 and 0.009 |

What remains in the light-curve column is a ~0.10 Msun star, the size of Jupiter, orbiting the target or a near twin. Such a star would give K of about 19 km/s on the star it orbits; in a near twin the blended velocity would still move by roughly half of that. Our velocity error is 0.39 km/s, so both are excluded. The third column removes those scenarios completely instead of weighting them.

**Reading: the false-positive probability is below 0.1 % in every run once the velocities are included, and 3 to 5 % at enlarged errors without them. This is not a formal validation**, because of the two inputs above. A giant planet is normally confirmed with a measured mass, and we only have an upper limit.

## Prior work on the mass
A nearly identical limit (K = -0.054 +- 0.390 km/s, 3.85 MJup) was public on 15 December 2026 as one row of a table in github.com/munimtechnologies/gaia-orbit-transits, marked "not verified". We found it after finishing this analysis. The two agree.

## Not verified by us
- The results of the Keck spectrum and of the ground-based transits, and any follow-up not posted on ExoFOP.

## To repeat
Run from the repository folder with Python 3.13: `pip install -r requirements.txt`, then for example `python3 codigo/10_fase_7703.py datos/gaia/gaia_velocidades_TOI-7703.csv`. The false-positive runs (`20_falsa_alarma_gemini.py`) need the 832 nm contrast curve from the ExoFOP page of TIC 88507544. Without it, `18_falsa_alarma.py` runs the version with no image. Comments in the code are in Spanish.
