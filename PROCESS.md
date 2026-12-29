# How this was done

All of the final checks were run on 29 December 2026, with AI tools writing and running the code.

1. **Starting point.** A first draft asked whether TOI-7703 was a planet or a binary. It used only the scatter of the Gaia velocities, which gave a loose limit of about 12 Jupiters.
2. **TESS first.** We measured 68 complete transits in seven sectors. Depth, shape and the missing second eclipse all pointed away from two similar stars. A second method, on the raw light, gave the same answer.
3. **Could it be a tiny star?** Size alone cannot tell a planet from the smallest stars. We injected the signals such a star would leave in the light curve and recovered them. The real data do not show them. That left a planet or a light brown dwarf.
4. **Rules before data.** Before we had the dated Gaia velocities, we wrote down when the fit would count and what we would say in each case (`codigo/REGLA_velocidades.md`, in Spanish).
5. **The weight.** The fit used the period and phase from TESS, so it had few ways to fool itself. All five rules were met. There was no signal, so the result is an upper limit. A second, separate fit gave the same value.
6. **The catalogue entry.** The binary catalogue has twice our period, and its two eclipses fall on our transits.
7. **Other people's data.** ExoFOP showed that other teams already have a spectrum, an image and two ground-based transits. The published image shows no companion.
8. **False alarms.** We estimated how often something else could imitate this signal. See the limits of that estimate in `METHODS.md`.
9. **Asking specialists.** The result was sent to astronomers who work on this star or on TESS follow-up, with the question of whether it looks right.

## What we got wrong or changed

- An early 95 % limit of 3.1 Jupiters came from a less careful method. We replaced it with 3.8.
- The first limits at 3 sigma did not cover a heavier host star. With 0.90 Suns the limit rises to 6.6.
- We thought the mass limit had not been published. After finishing, we found a nearly identical one from 15 December 2026.
- We first described the false-alarm estimate too strongly. It is not a formal validation.

## Still open

- Review by an astronomer.
- A measured mass, which needs a more precise spectrograph.
- The results of the spectrum and transits taken by other teams.
