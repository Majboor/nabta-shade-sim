# nabta-shade-sim

**Solar-geometry proof of concept for the shade claim in the *nabta* wellness park entry**
(Dubai AI Park Design Challenge — [aipark.dm.gov.ae/ai-competition](https://aipark.dm.gov.ae/ai-competition))

![nabta wellness loop — walkthrough render](assets/thumb-walkthrough.jpg)

The competition entry claims that the pergola-covered wellness loop at
**Al Safa 2 Park, Dubai** (25.163543 N, 55.230825 E) is **~92% shaded at 3 pm**.
This repo checks that number from first principles — real solar geometry, an
explicit slatted-pergola shadow model, and nothing but `numpy` + `matplotlib`.

**Result: at 15:00 local on June 21 the simulated loop is 91.6% shaded**
(sun elevation 53.7°, azimuth 275.9°), which supports the entry's "92% of the
loop shaded at 3 pm" claim to within rounding for the design pergola
(17 cm slats on edge, 25 cm deep, 20 cm pitch = 85% density, 2.70 m clear
height, canopy overhanging the 3.5 m path by 1.25 m per side).

![nabta wellness park — aerial render](assets/thumb-aerial.jpg)

## What this proves

- The sun position over Al Safa 2 Park is computed with the standard
  [NOAA solar equations](https://gml.noaa.gov/grad/solcalc/solareqns.PDF)
  (no lookup tables, no third-party solar library).
- A pergola of parallel slats over the 3.5 m loop path is modeled as real
  3-D boards casting ground shadows, for every daylight hour on both
  solstices (Jun 21 / Dec 21).
- The headline claim survives contact with the math: dense slats plus a
  modest canopy overhang keep the loop **~92% out of direct sun at 3 pm on
  the summer solstice** — the hottest hour of the hardest day.

## The math

**Solar position (NOAA).** With fractional year
`γ = 2π/365 · (N − 1 + (h − 12)/24)` for day-of-year `N` and local hour `h`:

- Equation of time (min):
  `EoT = 229.18 (0.000075 + 0.001868 cos γ − 0.032077 sin γ − 0.014615 cos 2γ − 0.040849 sin 2γ)`
- Declination (rad):
  `δ = 0.006918 − 0.399912 cos γ + 0.070257 sin γ − 0.006758 cos 2γ + 0.000907 sin 2γ − 0.002697 cos 3γ + 0.00148 sin 3γ`
- True solar time (min): `TST = 60h + EoT + 4·lon − 60·TZ`, hour angle `H = TST/4 − 180°`
- Elevation: `sin α = sin φ sin δ + cos φ cos δ cos H` (latitude `φ`)
- Azimuth (clockwise from N): `cos A = (sin δ − sin φ cos θz) / (cos φ sin θz)`,
  mirrored to the west after solar noon.

**Shadow model.** Slats run across the path, repeating along it with pitch
`p`, width `w`, vertical depth `d`, underside height `h`, canopy overhang
`v₀` per path edge. A ground point is in shadow if the sun ray through it
hits a slat. With `γᵣ = azimuth − path bearing`:

- Along-path coverage (periodic): `c_u = min(1, (w + d·cot α·|cos γᵣ|) / p)` —
  slat depth "closes" the gaps at oblique sun.
- Across-path coverage: the canopy shadow band
  `[−v₀, W + v₀]` drifts sideways by `z·cot α·sin γᵣ` for `z ∈ [h, h+d]`;
  its intersection with the path `[0, W]` gives `f_v`.
- Segment shaded fraction = `c_u · f_v`; the **loop** value averages this over
  all segment bearings (a closed loop sweeps every orientation uniformly).

## How to run

```bash
pip install -r requirements.txt   # numpy + matplotlib only
python3 solar_position.py         # prints the solstice sun paths
python3 shade_sim.py              # regenerates all plots, prints the 3 pm number
```

## Results

**Hour × slat-density heatmap (Jun 21).** Shade capture rises steeply with
slat density; the 15:00 column is labeled — 92% at 90% density, 91% at the
design's 85%:

![Shaded fraction heatmap](assets/shade_heatmap.png)

**Both solstices, all daylight hours.** The loop stays above 88% shaded from
10:00 to 15:00 on Jun 21. Winter coverage is honestly lower (40.6% at 15:00
on Dec 21, sun at 27.4°) — desirable in Dubai's mild winter:

![Solstice shade curves](assets/solstice_curves.png)

**Top-down shadows at 15:00, Jun 21.** With the sun WNW at 54° elevation, an
E–W segment is fully shaded while a N–S segment loses a ~0.7 m strip on its
west edge (75%); averaged around the loop: **91.6%**:

![Shadow plot at 3 pm](assets/shadow_3pm.png)

## Honest limitations

- **Direct beam only.** "Shaded" means blocked direct sun; diffuse sky and
  reflected radiation still reach the path (they matter for real thermal
  comfort, e.g. UTCI/MRT).
- **Idealized geometry.** Straight-segment approximation of the loop with
  uniformly distributed bearings; infinite periodic slat array (end effects
  ignored); no trees, buildings, people, or terrain — vegetation in the
  actual design would only add shade.
- **The result is parameter-sensitive.** 91.6% holds for the stated design
  pergola. Halve the density and 15:00 coverage drops to ~85% (see heatmap);
  raise the canopy or trim the overhang and the afternoon drift term erodes it.
- **Simplified astronomy.** NOAA closed-form equations (±~0.1° class), no
  atmospheric refraction, 365-day year, solstices fixed at Jun 21 / Dec 21.
- This is a **proof of concept** of the claim's plausibility, not a
  photometric or CFD-grade microclimate study.

## Links

- Challenge: [Dubai AI Park Design Challenge](https://aipark.dm.gov.ae/ai-competition)
- Solar equations: [NOAA General Solar Position Calculations](https://gml.noaa.gov/grad/solcalc/solareqns.PDF)

## License

[MIT](LICENSE)
