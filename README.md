# Forschungsprojekt_Vegetation
In here you can find the code of MGM with additional herbivory, uprooting, kd Increase and mowing. Furthermore statistical evaluation and tables.

# Scenario overview
All scenarios are run for the same lake (Chiemsee, lake 6) and the same set of species.
Simulation: 20 years, depths -0.5 / -1.5 / -3 /-5 m, output = last 2 years.
Each scenario is defined as a parameter vector (see `mk()` in the model_run_daily_parallel_all.R).
The parameters are passed to the Julia model as overrides and replace the defaults from `defaults.jl`.


| Set | Folder name pattern | What changes |
|---|---|---|
| base | `control` | nothing (reference) |
| type2 | `t2_g<gmax>_H<H>` | Holling Type II grazing |
| type3 | `t3_g<gmax>_H<H>_p<p>` | Holling Type III grazing |
| uprooting | `t3_g<gmax>_H<H>_p<p>_u<rate>_k0` | Type III grazing + uprooting |
| uprooting_kd | `t3_g<gmax>_H<H>_p<p>_u<rate>_k<kd>` | Type III grazing + uprooting + extra turbidity |
| mowing | `mowing` | periodic cutting of tall vegetation |
| bird | `bird_t3_g<gmax>_H<H>_z<z50>` | Type III grazing, decreasing with depth |
| fish | `fish_t3_g<gmax>_H<H>_z<z50>` | Type III grazing, increasing with depth |


## Parameters used in the scenario
| Parameter | Meaning | Unit |
|---|---|---|
| `MaxGrazing` (gmax) | Maximal grazing rate | g m^-2 d^-1 |
| `HGrazing` (H) | Vegetation biomass at which grazing reaches half of gmax | g m^-2 |
| `PGrazing` (p) | Hill exponent of the Type III response (Type II ignores it) | - |
| `UprootRate` | Fraction of individuals completely removed per day | d^-1 |
| `UprootKdIncrease` | Additional light attenuation caused by uprooting (bioturbation) | m^-1 |
| `GrazProfile` | Depth profile of grazing: 0 = none, 1 = birds, 2 = fish | - |
| `GrazDepth50` (z50) | Depth at which the grazing intensity is half of its maximum | m |
| `GrazSteep` | Width of the transition around z50 | m |
| `Mowing` | Mowing switch: 0 = off, 1 = on | - |


## 1. base ('control')
Reference run without any disturbance: no grazing, no uprooting, no mowing.
All other scenarios are compared to this run.

## 2. type2 - Holling Type II grazing
Grazing removes aboveground (shoot) biomass per day: 

loss = gmax * B / (B + H)

The response is hyperbolic: grazing increases quickly at low biomass and saturates at gmax.
There is no refuge at low plant densities, sparse vegetation is also grazed.
The number of individuals is not changed, only biomass.

- Grid: `MaxGrazing` = 2, 4, 8, 16, 32 g m^-2 d^-1 × `HGrazing` = 50, 100, 200 g m^-2 -> 15 scenarios
- Name example: `t2_g8_H100`

## 3. type 3 - Holling Type III grazing
Same as Type II, but with sigmoid response: 

 loss = gmax * B^p / (B^p + H^p)

 At low biomass grazing is very small (refuge effect). It rises steeply around H and then saturates at gmax.
 The exponent `p`controls how steep the curve is. Here p = 2.
 
- Grid: same as Type II (5 × 3), p = 2 -> 15 scenarios
- Name example: `t3_g8_H100_p2`

## 4. uprooting – Type III grazing + uprooting
Adds a second pressure that removes whole plants (e.g. fish or waterfowl pulling up plants to eat roots).
Each day a fixed fraction `UprootRate` of the individuals is removed.
Number of individuals and biomass are reduced proportionally.
This is independent of depth and independent of biomass.
The loss is added to the other mortality terms (background and wave mortality).
The total daily mortality is capped at 100 %.
The removed amount is recorded in the `consuAddmed` output.
No extra turbidity here (`UprootKdIncrease` = 0).

- Fixed: gmax = 2, H = 100, p = 2
- Grid: `UprootRate` = 0.0001, 0.0005, 0.005, 0.01 d^-1 -> 4 scenarios
- Name example: `t3_g2_H100_p2_u0.005_k0`

## 5. uprooting_kd – Type III grazing + uprooting + turbidity
Same as the uprooting set, but uprooting also stirs up sediment.
When uprooting is active, `UprootKdIncrease` is added to the vertical light attenuation coefficient Kd of the lake every day.
Less light reaches the plants.
Kd is a lake-wide value and does not vary with depth.

- Fixed: gmax = 2, H = 100, p = 2
- Grid: `UprootRate` (4 values, see above) × `UprootKdIncrease` = 0.1, 0.3, 0.6 m^-1 -> 12 scenarios
- Name example: `t3_g2_H100_p2_u0.005_k0.3`

## 6. mowing
Periodic cutting of the vegetation, without any grazing.
Mowing parameters come from `defaults.jl`:

- `MowingStartDay` = 152 and `MowingEndDay` = 273 (about 1 June to end of September)
- `MowingEvents` = 5 cuts, evenly spaced over this period (days 152, 182, 212, 243, 273)
- `MowingSurfaceBuffer` = 0.2 m: a cut only happens if the plant top is within 0.2 m of the water surface
- `MowingResidualHeight` = 0.5 m: the plants are cut back to this height. The removed biomass is `B * (h - residual) / h`.

Plants that are shorter than the residual height are not cut.
At the shallowest depth (-0.5m) the water depth equals the residual height, so mowing has no effect here.

## 7. ADDITIONAL bird – depth-dependent grazing (waterfowl)
Type III grazing with `GrazProfile`= 1.
Waterfowl graze more in shallow water. The intensity is highest near the surface and decreases with depth.
The intensity follows a logistic curve around `GrazDepth50` (z50) with transition width `GrazSteep`:

f(z) = 1 / (1 + exp((z - z50) / steep))

The factors f are normalised to a mean of 1 over simulated depths.
Each depth then uses `MaxGrazing * f(z)` as its maximal grazing rate.
The average grazing pressure over all depths stays the same, only the distribution over depth changes.
Because of the normalisation, the effective rate at shallow depths can be much higher than gmax and in deep water close to 0.
The realised grazing loss additionally depends on the available shoot biomass in each depth, so total consumption can still differ from the no-profile scenarios.

- Fixed: gmax = 2, H = 100, p = 2, steep = 0.3
- Grid: z50 = 1.0, 2.0 m -> 2 scenarios
- Name example: `bird_t3_g2_H100_z1`
    

## 8. ADDITIONAL fish – depth-dependent grazing (fish)
Same as bird, but with `GrazProfile` = 2: the grazing intensity increases with depth:

f(z) = 1 / (1 + exp(-(z - z50) / steep))

The only difference to the bird scenarios is the direction of the depth profile.

- Fixed: gmax = 2, H = 100, p = 2, steep = 0.3
- Grid: z50 = 1.0, 2.0 m -> 2 scenarios
- Name example: `fish_t3_g2_H100_z1`

## Total number of scenarios
1 + 15 + 15 + 4 + 12 + 1 + 2 + 2 = 52
