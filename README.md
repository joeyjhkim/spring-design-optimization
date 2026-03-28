# Helical Compression Spring Design Optimization

Minimum-mass helical compression spring subject to stress, deflection, surge,
manufacturability, and buckling constraints.  Material: ASTM A228 music wire.

---

## Files

| File | Purpose |
|------|---------|
| `spring_optimize.m` | Main script — runs `fmincon`, parametric sweep, calls plot function |
| `spring_analysis.m` | Core physics: given (d, D, Na), returns stress, deflection, f_n, mass |
| `spring_plot.m` | Generates Figures 1–4 |
| `README.md` | This file |

Run the project with:
```matlab
spring_optimize
```
MATLAB R2019b or later required (Optimization Toolbox for `fmincon`).

---

## Problem Statement

**Objective:** minimise spring mass
**Design variables:**

| Symbol | Description | Range |
|--------|-------------|-------|
| d | Wire diameter | 0.5 – 5 mm |
| D | Mean coil diameter | 5 – 50 mm |
| Na | Number of active coils | 3 – 20 |

**Fixed inputs:** F = 500 N load, f_op = 20 Hz operating frequency.

---

## Physics

### Wahl Stress Correction Factor

A helical spring wire is simultaneously loaded in torsion and direct shear, and
the inner surface of the coil sees a stress concentration due to curvature.
The Wahl factor captures both effects:

```
C   = D / d                          (spring index)
Kw  = (4C − 1)/(4C − 4) + 0.615/C
τ_max = Kw · (8·F·D) / (π·d³)
```

*Physical meaning:* the first term is the curvature correction (AM factor),
the second is the direct-shear correction.  For C = 6 (typical), Kw ≈ 1.25,
meaning the inner coil surface sees 25 % more stress than a straight-bar
torsion formula would predict.

### Deflection and Spring Rate

From Castigliano's second theorem applied to a helical spring (torsional energy
dominates, axial and bending energies neglected):

```
δ = 8·F·D³·Na / (G·d⁴)
k = G·d⁴ / (8·D³·Na)
```

Deflection scales strongly with D (cubed) — a small increase in coil diameter
dramatically softens the spring.

### Natural (Surge) Frequency

Treated as a distributed-mass elastic rod (fixed–free boundary, one end grounded):

```
f_n = (d / (π·D²·Na)) · √(G / (2·ρ))
```

*Physical meaning:* if the excitation frequency approaches f_n, coil-to-coil
impact (surge) occurs, causing fatigue and noise.  A margin of 13× over the
operating frequency is conservative good practice for valve-spring applications.

### Geometry (Closed & Ground Ends)

```
Ls = (Na + 2) · d         ← solid height
Lf = δ + Ls + 0.1·δ      ← free length (10 % clash clearance)
```

The two inactive end coils contribute to solid height but not to spring rate.

---

## Material: ASTM A228 Music Wire

| Property | Value |
|----------|-------|
| Shear modulus G | 81.7 GPa |
| Density ρ | 7 850 kg/m³ |
| Ult. tensile Sut | 2211 / d^0.145 MPa  *(d in mm)* |

The Sut curve reflects the well-known size effect in cold-drawn wire: finer wire
has higher strength per unit area.  Source: Shigley's Mechanical Engineering
Design, AP approximation for ASTM A228.

Allowable shear stress:
```
τ_allow = 0.45 · Sut    (Zimmerli static-load criterion)
```

---

## Constraints

| # | Mathematical form | Physical meaning |
|---|-------------------|-----------------|
| 1 | τ_max ≤ 0.45·Sut | Wire must not yield under maximum load |
| 2 | Ls < Lf | Spring must not be solid at maximum deflection |
| 3 | C ≥ 4 | Minimum index for coilability without mandrel cracking |
| 4 | C ≤ 12 | Maximum index before tangling and snarling occur |
| 5 | δ ≥ 10 mm | Spring must achieve the required stroke |
| 6 | f_n ≥ 13·f_op | Surge-avoidance margin (13× is conservative) |
| 7 | Lf/D ≤ 4 | Euler-column buckling limit for unguided spring |

---

## Optimization Method

`fmincon` with the interior-point algorithm is used.  To avoid local minima,
8 random Latin-hypercube starting points are tried; the best feasible solution
is retained.

A secondary brute-force sweep over the (d, D) grid (40 × 40 points) solves a
1-D scalar `fmincon` for Na at each point.  This produces the contour data used
in Figure 1 and the Pareto scatter in Figure 2, visually confirming the
`fmincon` optimum.

---

## Figures

| Figure | Content |
|--------|---------|
| `fig1_mass_contour.png` | Mass (g) contour over the (D, d) plane; spring-index and stress constraint boundaries; optimal point (yellow star) |
| `fig2_pareto_stress_deflection.png` | Scatter of all feasible designs in (δ, τ_max) space, coloured by mass; cyan star = optimum |
| `fig3_sensitivity.png` | Percentage change in optimal mass as each constraint is tightened or relaxed by ±10 % |
| `fig4_spring_rate_surface.png` | 3-D surface of spring rate k vs D and d (Na fixed at optimum) |

---

## Assumptions and Limitations

1. **Static load only.** Fatigue life is not evaluated; the 0.45·Sut criterion is
   for static (or infrequently cycled) springs.
2. **End conditions.** Closed-and-ground ends assumed throughout.
3. **Linear elasticity.** No plasticity, no residual stress from presetting.
4. **Circular cross-section wire.** No rectangular wire.
5. **Sut empirical fit** is valid roughly for 0.5 mm ≤ d ≤ 10 mm.
6. **Buckling model** (Lf/D < 4) is for an unguided spring on a flat seat; a
   guided spring could tolerate a higher ratio.
7. **Surge frequency formula** assumes both ends fixed; actual boundary
   conditions depend on mounting.

---

## SI / Imperial Conversion Quick Reference

| Quantity | SI | Imperial |
|----------|----|----------|
| Length | m | 1 m = 39.37 in |
| Force | N | 1 N = 0.2248 lbf |
| Stress | Pa | 1 MPa = 0.1450 ksi |
| Spring rate | N/m | 1 N/mm = 5.710 lbf/in |
| Mass | kg | 1 kg = 2.205 lbm |

---

## References

- Shigley, J.E. et al., *Mechanical Engineering Design*, 10th ed., McGraw-Hill.
- Wahl, A.M., *Mechanical Springs*, 2nd ed., McGraw-Hill, 1963.
- Associated Spring, *Design Handbook — Engineering Guide to Spring Design*, 1987.
- ASTM A228 / A228M, *Standard Specification for Steel Wire, Music Spring Quality*.
