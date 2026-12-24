# Compressor map → per-gear powerband charts

Research notes, 2026-12-10. Question: what does it take to turn a turbo compressor map into
per-gear powerband charts, and what other data is required?

**Units:** SI throughout. Every value taken from a US-customary source is converted, and all
formulas are given in their SI form.

**Short answer.** A compressor map is a *compressor* model, not an *engine* model. It says how
much air the wheel can move at a given pressure ratio and speed, and how efficiently. Power comes
from fuel energy × conversion efficiency; per-gear charts come from gearing. The map is one input
in a chain of six models, and it is the *only* one of the six that is normally published:

1. **Engine breathing** — volumetric efficiency vs RPM and manifold pressure (or a measured torque
   curve, which implies it).
2. **Charge path** — intercooler effectiveness, pressure drops, ambient conditions.
3. **Fuel and combustion** — LHV, lambda target, BSFC or brake thermal efficiency.
4. **Friction** — FMEP, or friction already folded into BSFC.
5. **Turbine side** — turbine map or measured boost, to know whether the assumed PR is achievable.
6. **Drivetrain and vehicle** — gear ratios, final drive, tyre radius, drivetrain efficiency,
   mass/road load, traction limit.

Second, a structural point that decides the chart design: **engine power vs RPM does not depend on
the gear.** At 6000 rpm a given engine makes the same kW in 1st, 3rd and 6th. What changes per gear
is road speed, hence wheel force, hence whether the tyre can put it down. So a per-gear chart must
be plotted against **road speed** (or wheel force / acceleration), not against RPM with gears
overlaid. An RPM-domain "powerband per gear" collapses into identical curves unless you model
per-gear boost or torque limits.

---

## 1. What the map actually gives you

A compressor map plots pressure ratio (y) against corrected mass flow (x), with measured speed
lines, efficiency islands, a surge line on the left and a choke line on the right
([Garrett Turbo Tech 103](https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf);
[BorgWarner](https://www.borgwarner.com/aftermarket/news/2022/05/23/understanding-compressor-maps-sizing-a-turbocharger)).

Pressure ratio on absolute pressures (total/stagnation in rig measurement; Garrett's selection
maths uses absolute inlet and outlet):

$$PR = \frac{p_{2c}}{p_{1c}}$$

Garrett's selection articles use absolute inlet and outlet pressure and include intake depression
upstream of the compressor ([Garrett part 2](https://www.garrettmotion.com/news/newsroom/article/how-to-select-a-turbo-part-2-understanding-calculations-to-turbo-any-engine/)).

Map axes are **corrected**, i.e. referred to standard inlet conditions
([Purdue, *Notes on Turbojet Engine Modeling*](https://engineering.purdue.edu/~zak/NSF_pro/GTE-model_v2.pdf), slides 39–41):

$$\theta = \frac{T_1}{T_{ref}},\quad \delta = \frac{p_1}{p_{ref}},\quad
\dot m_c = \dot m\frac{\sqrt{\theta}}{\delta},\quad N_c = \frac{N}{\sqrt{\theta}}$$

Purdue states $p_{ref} = 101.3$ kPa, $T_{ref} = 288.15$ K; other map datasheets use 298.15 K.
**The reference conditions are part of the map's metadata.** Using the wrong reference shifts every
operating point.

To use a map on a real car you go the other way: pick an inlet condition ($T_1$, $p_1$), convert
your actual flow to corrected flow, then read efficiency and speed — and convert the map's
corrected speed back to shaft speed with $N = N_c\sqrt{\theta}$.

**What the map does not contain:** volumetric efficiency, charge-cooling, fuel, combustion
efficiency, friction, exhaust side, gearing, vehicle. Nothing about power.

Two caveats worth writing down now:

- Maps are **housing- and trim-specific** and measured on a flow rig. The same wheel in a different
  A/R housing is a different map.
- Maps are **steady-state**. Transient behaviour needs turbo inertia and the shaft balance
  $\Theta_{tc}\,\dot\omega_{tc} = T_t - T_c + T_{ext}$
  ([ETH, *Turbocharger Modeling*](https://ethz.ch/content/dam/ethz/special-interest/mavt/dynamic-systems-n-control/idsc-dam/Lectures/System-Modeling/Slides_HS17/Lecture_8_Turbocharger_Modeling.pdf), slide 3).

---

## 2. The conversion chain

```mermaid
flowchart LR
  M["Compressor map<br/>m_c, PR, eta_c, N_c"] --> OP["Operating point<br/>solve N_c s.t. map flow = engine demand"]
  VE["VE map or torque curve"] --> AIR
  OP --> CT["Charge temp<br/>T2, intercooler, dp"]
  CT --> AIR["Manifold density → m_air"]
  AIR --> FU["Fuel → brake power<br/>AFR, LHV, BSFC"]
  FU --> LO["Losses<br/>FMEP, accessories"]
  LO --> WH["Wheel power / force<br/>i_g, i_f, r_w, eta_dt"]
  WH --> CH["Per-gear chart over road speed"]
  TU["Turbine map / power balance"] -.->|"can the boost be held?"| OP
  LI["Limits: surge, choke,<br/>overspeed, knock, EGT, traction"] -.-> CH
```

### 2.1 Close the operating point (the only implicit equation)

The map gives flow capability as a function of $(N_c, PR)$. The engine demands a flow that is a
function of $(N, p_{man}, T_{man}, \eta_v)$. At a given RPM and boost target, PR and $\eta_v$ are
known, so the only unknown is **where on the map you sit**. Solve for the speed line $N_c$ such
that

$$\dot m_c^{\text{map}}(N_c, PR) = \dot m_{\text{engine}}(N, PR)$$

then read $\eta_c$ at that point. This is what "plotting the operating line" means in Garrett's
procedure — they do it point-by-point at peak torque and peak power.

Instead of solving, you can pass the measured boost target table as the input (see §2.4). Then PR
is known and you still need the flow to locate the point, because $\eta_c$ — and therefore charge
temperature — depends on it.

### 2.2 Charge temperature and density

Compressor outlet temperature and shaft power
([NASA GRC](https://www.grc.nasa.gov/www/k-12/airplane/compth.html),
[ETH](https://ethz.ch/content/dam/ethz/special-interest/mavt/dynamic-systems-n-control/idsc-dam/Lectures/System-Modeling/Slides_HS17/Lecture_8_Turbocharger_Modeling.pdf) slides 21–22):

$$T_{2} = T_1\left[1 + \frac{PR^{(\gamma-1)/\gamma}-1}{\eta_c}\right],
\qquad
P_c = \dot m\,c_p\,T_1\,\frac{PR^{(\gamma-1)/\gamma}-1}{\eta_c}$$

Intercooler as a heat exchanger with effectiveness $\varepsilon$ (standard definition, the one
number you need):

$$T_{2'} = T_2 - \varepsilon\,(T_2 - T_{amb}),\qquad p_{man} = PR\cdot p_{1c} - \Delta p_{\text{cold}}$$

Garrett's plumbing losses are ≈7 kPa on a good system and 28 kPa or more on a restrictive one;
manifold temperatures are ≈38–54 °C intercooled and 79–149 °C without an intercooler
([Turbo Tech 103](https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf)).

### 2.3 Airflow to brake power

Four-stroke engine airflow, with $N$ in rpm:

$$\dot m_{air} = \eta_v\,\frac{p_{man}}{R\,T_{man}}\,V_d\,\frac{N}{120}$$

This is the same equation Garrett publishes as `MAPreq`, rearranged
([Turbo Tech 103](https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf)).
ETH writes it as $\dot m_{air} = \frac{p}{RT}\cdot\frac{\omega_e}{4\pi}V_d\lambda_{vol}$
([slide 29](https://ethz.ch/content/dam/ethz/special-interest/mavt/dynamic-systems-n-control/idsc-dam/Lectures/System-Modeling/Slides_HS17/Lecture_8_Turbocharger_Modeling.pdf)).

Then fuel, then power:

$$\dot m_f = \frac{\dot m_{air}}{\lambda\,AFR_{st}},
\qquad
P_b = \dot m_f\,LHV\,\eta_{bt}
\quad\text{or}\quad
P_b = \dot m_f/BSFC$$

with $\eta_{bt} = 3.6/(BSFC \cdot LHV)$ for BSFC in kg/kWh and LHV in MJ/kg. Garrett's airflow
target relation is this inverted, $\dot m_{air} = AFR \cdot BSFC \cdot P_b$ with the same units
([part 2](https://www.garrettmotion.com/news/newsroom/article/how-to-select-a-turbo-part-2-understanding-calculations-to-turbo-any-engine/)).

Note the chain's weak link: **BSFC/$\eta_{bt}$ is doing all the thermodynamic work**, and a single
number is a crude stand-in. It is the parameter to replace first with a measured map (or with an
indicated-efficiency + FMEP split).

### 2.4 Turbine side — a consistency check, not a nicety

The compressor does not decide its own boost. The turbine must deliver $P_c$ plus bearing loss:

$$P_t = \dot m_{exh}\,c_p\,T_3\left(1 - TPR^{-(\gamma-1)/\gamma}\right)\eta_t
\;\ge\; P_c$$

and shaft equilibrium ties TPR to CPR
([NASA, compressor–turbine matching](https://www.grc.nasa.gov/www/k-12/airplane/ctmatch.html)):

$$TPR^{(\gamma-1)/\gamma} = 1 - \frac{T_1\left(CPR^{(\gamma-1)/\gamma}-1\right)}{\eta_c\,\eta_t\,T_3}$$

DieselNet makes the practical version of the same point: extending the compressor's usable map is
only useful "if the turbine can provide sufficient power to the compressor"
([DieselNet](https://dieselnet.com/tech/air_turbo_map.php)).

If you skip this, low-RPM operating points on the chart become fiction: you will draw boost that no
turbine could spool to. Two options: model it, or take the boost target from a datalog and mark
those points as measured rather than predicted.

### 2.5 Losses

Brake from indicated, via friction mean effective pressure:

$$P_b = P_i - FMEP\cdot V_d\cdot\frac{N}{120},\qquad
FMEP = A + B\,p_{max} + C\,S_f + D\,S_f^2,\quad S_f = \frac{\omega S}{2}$$

Chen–Flynn correlation; worked example with constants for a 2.0 L four
([x-engineer](https://x-engineer.org/mechanical-efficiency-friction-mean-effective-pressure-fmep/)).
Pressures here are in bar (1 bar = 100 kPa), which keeps the published coefficients intact.
If you instead start from BSFC/$\eta_{bt}$ at the brake, friction is already inside it — do not
subtract it twice.

### 2.6 Drivetrain and road speed

$$v = \frac{2\pi r_w N}{60\,i_g\,i_f},
\qquad
F_{wheel} = \frac{\eta_{dt}\,T_e\,i_g\,i_f}{r_w},
\qquad
P_{wheel} = \eta_{dt}P_b$$

([x-engineer, gear speed](https://x-engineer.org/calculate-wheel-vehicle-speed-engine-speed/)).
$r_w$ is the **dynamic/rolling** radius (distance per revolution), not the unloaded geometric
radius — NPTEL tabulates it per tyre size
([NPTEL, Module 2 Lecture 3](https://ocw.nthu.edu.tw/ocw/upload/124/news/[%E9%9B%BB%E5%8B%95%E6%A9%9F%E6%A2%B0L30%E8%A3%9C%E5%85%85%E6%95%99%E6%9D%90]IIT_Motion%20and%20dynamic%20equations%20for%20vehicles.pdf)).

Drivetrain efficiency is not one number for all gears, but a component product; x-engineer's
worked RWD example gives 0.841 (0.94 gearbox × 0.98 propshaft × 0.93 diff × 0.98 driveshafts), with
FWD higher and AWD lower
([x-engineer](https://x-engineer.org/drivetrain-losses-efficiency/)).

Shift window geometry, needed to define each gear's band:

$$N_{in,g} = N_{shift}\cdot\frac{i_g}{i_{g-1}}$$

### 2.7 Limits that clip the chart

- **Surge** (left boundary) and **choke** (right, Garrett defines it as $\eta_c < 58\%$)
  ([Turbo Tech 103](https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf)).
  At low RPM WOT the operating line walks toward surge; that is precisely the low-speed end of
  1st/2nd gear.
- **Turbo overspeed** (top speed line).
- **Knock**: charge temperature after the intercooler is a first-order input, so the same boost
  point is feasible on a cold day and not on a hot one. Requires octane, CR, IAT, timing.
- **EGT** on the turbine side.
- **Traction**: $F_{max} \approx \mu\,W_{driven}$, with load transfer; NPTEL gives adhesion
  coefficients 0.75–0.85 dry and the axle-load equations
  ([NPTEL](https://ocw.nthu.edu.tw/ocw/upload/124/news/[%E9%9B%BB%E5%8B%95%E6%A9%9F%E6%A2%B0L30%E8%A3%9C%E5%85%85%E6%95%99%E6%9D%90]IIT_Motion%20and%20dynamic%20equations%20for%20vehicles.pdf)).

---

## 3. Worked example (illustrative, not a real car)

2.0 L four-stroke, 6000 rpm, $T_1 = 298$ K, $p_1 = 98.3$ kPa (3 kPa depression), PR 2.2,
$\eta_c = 0.72$, $\varepsilon = 0.75$, cold-side $\Delta p$ 6 kPa, $\eta_v = 0.95$,
$\lambda = 0.85$ (AFR 12.5), BSFC 0.33 kg/kWh, LHV 43 MJ/kg.

| Quantity | Value |
|---|---|
| $T_2$ (compressor out) | 402.6 K |
| $T_{2'}$ (after IC) | 324.3 K |
| $p_{man}$ | 210.3 kPa |
| Manifold density | 2.26 kg/m³ |
| $\dot m_{air}$ | 0.215 kg/s |
| Corrected flow (288.15 K / 101.3 kPa ref) | 0.225 kg/s |
| Compressor power | 22.6 kW |
| Fuel flow | 61.8 kg/h |
| Brake power / torque / BMEP | 187.4 kW / 298 N·m / 18.7 bar |
| Brake thermal efficiency implied | 25.4 % |

Cross-check: Garrett's rule of thumb converts to ≈0.94–1.04 kW per g/s of airflow; at 215 g/s that
is 202–223 kW. Our 187 kW sits at the conservative end, consistent with BSFC 0.33 rather than a
race calibration near 0.30.

Repeating at 3000 rpm with PR 1.6, $\eta_c = 0.70$, $\eta_v = 0.92$: $p_{man}$ 151 kPa,
$\dot m_{air}$ 0.077 kg/s (77 g/s corrected), compressor power 4.8 kW, 67.6 kW brake.
Note how little the map is doing here — the **boost target table**, not the map, sets the shape.

### Same engine, six gears, at the 6000 rpm point

Hypothetical 6MT, $i_f = 3.5$, $r_w = 0.32$ m, $\eta_{dt} = 0.86$, shift at 6500 rpm.

| Gear | $i_g$ | $N_{in}$ (rpm) | $v_{in}$ (km/h) | $v_{top}$ (km/h) | Span (km/h) | Force at 6000 rpm (N) | Power at 6000 rpm (kW) |
|---|---|---|---|---|---|---|---|
| 1 | 3.60 | 1000 | 9.6 | 62.2 | 52.7 | 10 101 | 161.2 |
| 2 | 2.19 | 3954 | 62.2 | 102.3 | 40.1 | 6 145 | 161.2 |
| 3 | 1.55 | 4600 | 102.3 | 144.5 | 42.2 | 4 349 | 161.2 |
| 4 | 1.16 | 4865 | 144.5 | 193.1 | 48.6 | 3 255 | 161.2 |
| 5 | 0.94 | 5267 | 193.1 | 238.3 | 45.2 | 2 638 | 161.2 |
| 6 | 0.78 | 5394 | 238.3 | 287.2 | 48.9 | 2 189 | 161.2 |

Identical power, 4.6× spread in wheel force. **That is the per-gear chart.**

Traction at 1500 kg, 58 % static front load, μ 0.85: 7254 N available statically, ~6475 N with
3 m/s² load transfer on a FWD. So gear 1's modelled 10.1 kN is undeliverable, gear 2 is marginal,
gears 3+ are fine. With 400 N·m at the torque peak, 1st gear demands 13.5 kN at 33 km/h — the chart
must be clipped, not annotated.

---

## 4. What the per-gear chart should actually plot

Pick one primary form:

1. **Wheel power (or brake power) vs road speed**, one curve per gear. Best for "where is the
   power" questions. Exhibits the sawtooth.
2. **Wheel force vs road speed** with the road-load curve overlaid. Best for acceleration and
   top-speed questions; the intersections are the speed limits per gear.
3. **Acceleration (g) vs road speed.** Needs mass, CdA, Crr; the derivative of (2).

Per-gear scalar metrics worth computing, because "powerband" is otherwise undefined:

- **Usable band**: $\{\omega : P(\omega) \ge \alpha P_{max}\}$, reported as an RPM window and a
  km/h window per gear.
- **Power area in gear**: $A_g = \int_{\omega_{in,g}}^{\omega_{shift}} P(\omega)\,d\omega$ —
  the work available per unit of engine inertia, a defensible definition of "powerband strength".
- **Force margin**: $F_{wheel} - F_{roadload}$ at each speed, clipped by $F_{max}$.

---

## 5. Annotating the map with the operating region

The annotation is a projection of driving states onto the map's two coordinates:

$$x = \dot m_{air}\frac{\sqrt{\theta}}{\delta},
\qquad
y = \frac{p_{man} + \Delta p_{\text{cold}}}{p_{1c}}$$

Gear, road speed, pedal and ambient enter only through those two terms.

### 5.1 The degenerate case — handle it first

At steady WOT, fixed RPM and fixed ambient determine PR (the boost target) and $\dot m_{air}$ (the
engine demand). Neither contains the gear. Therefore:

- the steady-WOT locus is **one curve**, not one curve per gear;
- each gear **occupies a segment** of it — its RPM window from post-shift entry to the shift RPM;
- plotting six steady-WOT curves per gear draws the same line six times.

Two consequences. At a constant boost target the locus is **nearly horizontal** — constant PR, flow
rising with RPM — and it slopes downward only where boost tapers; a strongly diagonal operating
line in a published example is a boost-taper artefact, not a gearing one. And road speed is not a
map coordinate: one road speed maps to **one point per gear** on that locus, which is the only
genuinely per-gear annotation available in steady state ("100 km/h: 3rd at A, 4th at B").

For the §3 engine, a flat 1.9 PR target would place the locus from 0.073 kg/s corrected at 2500 rpm
to 0.209 kg/s at 6500 rpm — ≈2.8:1 in flow — and every gear's segment lies inside it.

### 5.2 Iso-power curves are vertical

Under the airflow → fuel → power chain (§2.3), power depends on air mass flow alone at fixed
$\lambda$, $AFR_{st}$ and $\eta_{bt}$; PR does not appear:

$$P_b = \dot m_{air}\,\frac{LHV\,\eta_{bt}}{\lambda\,AFR_{st}}
\;\propto\; \dot m_c\ \text{at fixed inlet conditions}$$

So iso-power lines are **vertical** on the map. PR is only *how* you reach a given flow at a given
displacement and RPM — which is exactly why every published sizing rule of thumb is one-dimensional
in airflow ([BorgWarner](https://www.borgwarner.com/aftermarket/news/2022/05/23/understanding-compressor-maps-sizing-a-turbocharger)).
Annotate power as vertical bands; do not try to read it off the y-axis.

### 5.3 What genuinely differs per gear

Only four effects, and only one is steady-state:

| Effect | Mechanism | Moves the point |
|---|---|---|
| Per-gear boost/torque limits | ECU torque limiting or traction control in 1st/2nd | vertically (PR), creating a real per-gear region |
| Ambient / heat-soak band | $T_1$ and intercooler $\varepsilon$ vary | both axes — turns the line into a band |
| Lugging tip-in transient | PR builds before flow rises | left and up, toward surge |
| Duty cycle | time spent in region | weights the annotation, not its position |

The lugging case is where per-gear annotation earns its keep: WOT at 1500 rpm in 6th demands a high
PR at low corrected flow, which no steady-state sweep will show and no other gear reproduces.

### 5.4 Three ways to build the region

- **Quasi-static sweep (cheap).** Enumerate gear × road speed × pedal, compute $(x, y)$, take the
  hull per gear. Needs the 2-D boost schedule, not just the WOT row. Produces bands, not
  trajectories.
- **Transient sim (targeted).** 1-D shaft dynamics $\Theta_{tc}\dot\omega_{tc} = T_t - T_c$ plus a
  wastegate/VGT law, stepped from each (gear, speed) at tip-in; record the peak PR at the lowest
  flow. This is the only way to get the surge-exposure envelope.
- **Measured (ground truth).** Log MAP, IAT, MAF, RPM and gear on road or dyno; project the log.

### 5.5 What to draw, in order of value

1. WOT locus, thick, with gear segments labelled and ticks at the shift RPM and the post-shift
   entry RPM.
2. Surge-margin line and choke line.
3. Tip-in trajectories per gear, shaded — the region that actually risks surge.
4. Iso-power bands (vertical).
5. Ambient envelope as a band around the locus (see §5.7).
6. Duty-cycle shading, if the question is thermal or durability rather than performance.

### 5.6 Surge margin, defined explicitly

Conventions differ, so state yours. Flow-based, at constant corrected speed:

$$SM = 1 - \frac{\dot m_{c,\text{surge}}(N_c)}{\dot m_{c,\text{op}}},$$

positive meaning "right of the surge line" ([surge line meaning per Garrett](https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf)).
A pressure-based variant, $PR_{\text{surge}}/PR_{\text{op}} - 1$, appears in the literature and gives
different numbers on the same point.

### 5.7 Ambient sensitivity — why one line is not enough

- **Intake temperature.** $+30$ K shifts corrected flow by $\sqrt{328/298} = +4.9\%$ at the same
  actual operating point. Two same-RPM pulls, cold and heat-soaked, are two different x positions.
- **Altitude.** The same 100 kPa gauge boost is PR 2.05 at sea level and 2.19 at 1000 m.
- **Intercooler soak.** $\varepsilon$ falls with low airflow and repeated pulls, so the heat-soaked
  band is widest at low road speed — disproportionately in the low gears.

An annotated map is therefore valid for one ambient condition unless the band is drawn.

### 5.8 Traps specific to the annotation

- **Part-load is not a map point.** With the throttle closed the compressor recirculates through the
  bypass valve and the operating point sits left of the surge line by design. Annotating "the
  turbo's whole life" means annotating flow that never reaches the engine.
- **PR ≠ boost.** Add back inlet depression and the cold-side drop, or the whole region sits too low.
- **No time axis.** A sweep-derived region is a set of steady states. Lugging surge exposure has to
  come from a transient run or a datalog.
- **Corrected-flow drift.** Ambient changes move points horizontally, so overlaying a summer log on a
  winter-annotated map misplaces everything.

### 5.9 Extra data beyond the §6 inventory

| Datum | Why it is needed | Have? |
|---|---|---|
| Boost/MAP target vs pedal **and** RPM | a region, not a line; the WOT row is the minimum viable | no |
| Per-gear torque/boost limits | the only steady-state per-gear difference | no |
| Ambient envelope (temperature, altitude) | validity range of the annotation | no (pick one) |
| Intercooler $\varepsilon$ vs airflow and soak | width of the band | no |
| Turbo inertia, wastegate/VGT actuator law | tip-in trajectories (§5.4) | no |
| Duty-cycle weights | time-in-region shading | no |

## 6. Data inventory — the actual answer

Legend: **T0** blocking (no chart without it), **T1** accuracy, **T2** physics-consistent boost,
**T3** chart semantics. "In map?" = does the compressor map already supply it.

| # | Datum | Symbol / units | Where it enters | Typical | Tier | In map? |
|---|---|---|---|---|---|---|
| 1 | Displacement | $V_d$ m³ | engine flow | — | T0 | no |
| 2 | Volumetric efficiency map, or a dyno torque curve | $\eta_v(N, p_{man})$ | engine flow; the single biggest lever | 95–99 % peak 4-valve, 88–95 % 2-valve [G1] | T0 | no |
| 3 | Boost/MAP target vs RPM, and vs pedal | $p_{man}(N,\text{pedal})$ | fixes the operating locus, or the region | — | T0 | no |
| 4 | Gear ratios, final drive | $i_g, i_f$ | road-speed axis | — | T0 | no |
| 5 | Dynamic wheel radius | $r_w$ m | road-speed axis, wheel force | table by tyre size [N1] | T0 | no |
| 6 | Drivetrain efficiency | $\eta_{dt}$ | wheel power/force | 0.84 RWD worked example [X2] | T0 | no |
| 7 | Ambient $p$, $T$ | $p_{amb}, T_{amb}$ | corrected flow, density | ISA [P1] | T1 | no |
| 8 | Compressor inlet depression | $\Delta p_{in}$ | PR | ≈7 kPa typical, more if restrictive [G1] | T1 | no |
| 9 | Intercooler effectiveness | $\varepsilon$ | $T_{man}$, density | 0.6–0.8 typical (calibrate) | T1 | no |
| 10 | Cold-side pressure drop | $\Delta p_{cold}$ | PR, MAP | 7–28 kPa [G1] | T1 | no |
| 11 | Fuel LHV, stoich AFR | $LHV$, $AFR_{st}$ | fuel flow → power | 43 MJ/kg (fuel datasheet); 14.7 [G2] | T1 | no |
| 12 | AFR/lambda target vs load | $\lambda$ | fuel flow | rich-WOT calibration, typically 0.80–0.90 — take from the map/log | T1 | no |
| 13 | BSFC or brake thermal efficiency map | $BSFC$, $\eta_{bt}$ | brake power | 0.30–0.36 kg/kWh turbo petrol [G1] | T1 | no |
| 14 | FMEP model or motoring torque | $FMEP$ | indicated→brake | Chen–Flynn [X3] | T1/T2 | no |
| 15 | Compressor map + ref conditions + max speed | $\dot m_c, PR, \eta_c, N_c$ | everything | — | T0 | **yes** |
| 16 | Turbine map (or A/R, $\eta_t$) | $\dot m_t, TPR, \eta_t$ | feasibility of boost | rarely published | T2 | no |
| 17 | Exhaust manifold pressure / backpressure | $p_3$ | TPR, pumping | — | T2 | no |
| 18 | Exhaust temperature model | $T_3$ | turbine power | — | T2 | no |
| 19 | Wastegate/VGT behaviour | actuator law | achievable boost | — | T2 | no |
| 20 | Turbo inertia, bearing friction | $\Theta_{tc}$ | transients only [E1] | — | T2 | no |
| 21 | Knock limits | octane, CR, IAT, timing | feasible PR | — | T2 | no |
| 22 | EGT limit, turbo speed limit, MAP sensor range, per-gear torque limit | — | feasible PR | — | T2 | no |
| 23 | Vehicle mass, CdA, Crr | $m, C_dA, f_r$ | road load, accel | $f_r$ 0.01 tarmac [N1] | T3 | no |
| 24 | Driven-axle load, CG height, wheelbase, μ | — | traction clip | μ 0.75–0.85 dry [N1] | T3 | no |
| 25 | Shift schedule, shift time, converter stall | — | gear bands | — | T3 | no |
| 26 | Datalog: MAP, IAT, MAF, RPM, WGDC; dyno curve | — | validation | — | T0* | no |

\* T0 for validating anything; the model will be wrong without it and you will not know by how much.

Source keys: [G1] Garrett Turbo Tech 103, [G2] Garrett part 2, [B1] BorgWarner, [N1] NASA GRC
compressor thermodynamics, [N2] NASA GRC compressor–turbine matching, [E1] ETH lecture 8,
[P1] Purdue notes, [X1] x-engineer gear speed, [X2] x-engineer drivetrain, [X3] x-engineer FMEP,
[NP] NPTEL vehicle dynamics, [D1] DieselNet.

**Minimum viable chart** (T0 + a few T1): compressor map, VE curve, boost target table, IC
effectiveness, fixed AFR, BSFC, gearing, wheel radius, drivetrain efficiency, traction. That
produces a defensible per-gear chart in a day, with the turbine treated as "trust the datalog".

**Then, in order of payoff**: measured VE map → turbine feasibility (or measured boost) → knock/EGT
derate → transient (turbo inertia) → vehicle road-load overlay for acceleration.

---

## 7. Two build paths, and which one the map is good for

**Forward (physics):** boost target → operating point → charge → fuel → power → gears. The map is
essential; it sets efficiency and flags surge/choke. This is the only path that yields a *predicted*
per-gear chart.

**Inverse (sizing):** target power → required airflow → required MAP → point on map. This is
Garrett's published procedure and it produces **one operating line**, not a per-gear chart. It
answers "is this turbo big enough", not "what is the powerband".

If a measured torque curve already exists, a third path is cheaper: the torque curve *is* the power
model, and the map is used only to check that the turbo can supply the implied airflow at each RPM
(and to show margin to surge/choke). **Inverting a torque curve through the flow equation gives you
$\eta_v(N)$ directly** — that is usually the fastest way to get input #2.

---

## 8. Traps, verified where possible

1. **Absolute vs relative temperature.** Garrett's published `MAPreq` is a US-customary equation
   that requires an absolute temperature, while the chart prints a relative one. Their worked
   example (0.333 kg/s, 2.0 L, 7200 rpm, VE 0.92 → 283 kPa) only reconciles if the manifold
   temperature is 328 K; the number printed on the chart is not a temperature you can use as-is.
   In SI, with $R = 287.05$ J/(kg·K) and kelvin, the ambiguity cannot arise.
2. **Corrected vs actual.** Map flow and speed are corrected to the map's reference conditions. Mix
   them with actual flow and every point shifts.
3. **PR is not boost.** PR spans compressor inlet (with depression) to compressor outlet; MAP is
   downstream of the intercooler and throttle. Two different $\Delta p$ terms.
4. **Density, not pressure, makes power.** The intercooler's effect on $\eta_v$ and charge density
   is often larger than the turbo's efficiency difference between two candidate wheels.
5. **$\eta_v$ is defined on manifold density**, so a model that uses $\eta_v$ from an NA engine and
   the same curve under boost will mispredict badly.
6. **Steady state only.** The map has no spool. Per-gear charts derived from it are quasi-static;
   gear 1 in reality never sits at the WOT steady point for long.
7. **Housing-specific maps.** Do not reuse a wheel's map across A/R variants.
8. **Extrapolation.** Points outside the highest measured speed line are guesses; the map's right
   edge has speed lines packed tightly, so a small flow error is a large speed error (Garrett).
9. **Efficiency island ≠ usable region.** Knock limits often cut the high-boost, high-efficiency
   region before the map does.
10. **Gear-independent power.** If a per-gear chart shows different engine power at the same RPM
    between gears, something is modelled that is not engine physics (torque limiting, per-gear
    boost limits, or a plotting bug).

---

## 9. Validation plan

1. Steady-state dyno pull: log RPM, MAP, IAT, MAF, WGDC, EGT, lambda.
2. Feed the logged boost curve into the model and compare predicted vs measured airflow; a
   consistent bias means VE or the reference conditions are wrong.
3. Compare predicted brake power to the dyno curve; the ratio is the BSFC/$\eta_{bt}$ correction.
4. Plot the derived operating line on the map: it should stay right of surge and left of choke at
   every logged point — a cheap independent check on the whole chain.
5. Acceleration run in one gear: compare predicted vs measured time-to-speed; errors here are
   usually mass, traction clip, or drivetrain efficiency rather than the turbo.

---

## 10. Open questions for this project

- What is the input artefact: a map image, a CSV from a turbo vendor, or a specific car's ECU log?
  Images imply digitisation of speed lines and efficiency contours; that is its own small problem.
- Do we have a VE map or only a published torque curve? (Determines forward vs inverse path.)
- Do we model the turbine, or trust a logged boost curve? (Biggest accuracy/complexity trade.)
- Are there per-gear torque limits in the ECU? If yes, they belong in the chart as separate curves.
- Which single chart is the deliverable: power vs road speed, force vs road speed, or acceleration?
- Is the map annotation WOT-only (one locus, needs a boost curve) or the full pedal envelope (a
  region, needs a 2-D boost schedule)?

---

## Sources

| Key | Source | Used for |
|---|---|---|
| G1 | Garrett Motion, *Turbo Tech 103 — Expert: Compressor Mapping* (PDF, 2019) — https://www.garrettmotion.com/wp-content/uploads/2019/10/GAM_Turbo-Tech-103_Expert-1.pdf | map anatomy, surge/choke, PR, VE/BSFC/AFR typical values, MAP from airflow |
| G2 | Garrett Motion, *How To Select A Turbo Part 2: Calculations* (2023) — https://www.garrettmotion.com/news/newsroom/article/how-to-select-a-turbo-part-2-understanding-calculations-to-turbo-any-engine/ | PR with depression, airflow ↔ power relation, operating-line plotting |
| B1 | BorgWarner, *Understanding Compressor Maps* (2022) — https://www.borgwarner.com/aftermarket/news/2022/05/23/understanding-compressor-maps-sizing-a-turbocharger | corrected-flow axis, surge/choke, airflow ↔ power rule of thumb |
| N1 | NASA Glenn, *Compressor Thermodynamics* — https://www.grc.nasa.gov/www/k-12/airplane/compth.html | compressor work and temperature ratio |
| N2 | NASA Glenn, *Compressor–Turbine Matching* — https://www.grc.nasa.gov/www/k-12/airplane/ctmatch.html | turbine work, TPR from CPR |
| E1 | ETH Zurich IDSC, *Lecture 8 — Turbocharger Modeling* (2017) — https://ethz.ch/content/dam/ethz/special-interest/mavt/dynamic-systems-n-control/idsc-dam/Lectures/System-Modeling/Slides_HS17/Lecture_8_Turbocharger_Modeling.pdf | compressor/turbine equations, shaft inertia, engine power ≈ f(fuel), airflow equation |
| P1 | S. Żak, *Notes on Turbojet Engine Modeling*, Purdue (2013) — https://engineering.purdue.edu/~zak/NSF_pro/GTE-model_v2.pdf | corrected parameters, δ/θ, standard reference conditions |
| X1 | x-engineer, *Wheel and vehicle speed from engine speed* — https://x-engineer.org/calculate-wheel-vehicle-speed-engine-speed/ | $v(N, i_g, i_f, r_w)$ |
| X2 | x-engineer, *Drivetrain losses (efficiency)* — https://x-engineer.org/drivetrain-losses-efficiency/ | component efficiencies, 0.841 RWD |
| X3 | x-engineer, *FMEP* — https://x-engineer.org/mechanical-efficiency-friction-mean-effective-pressure-fmep/ | Chen–Flynn FMEP |
| NP | NPTEL, *Motion and dynamic equations for vehicles* — https://ocw.nthu.edu.tw/ocw/upload/124/news/[%E9%9B%BB%E5%8B%95%E6%A9%9F%E6%A2%B0L30%E8%A3%9C%E5%85%85%E6%95%99%E6%9D%90]IIT_Motion%20and%20dynamic%20equations%20for%20vehicles.pdf | rolling resistance, drag, adhesion limit, dynamic wheel radius table |
| D1 | DieselNet, *Compressor Map Width Enhancement* — https://dieselnet.com/tech/air_turbo_map.php | turbine must supply the compressor's power |

Notes on source quality: G1/G2/B1 are first-party manufacturer documents (authoritative for map
semantics and their own selection maths, marketing in tone). N1/N2 are government reference pages.
E1/P1/NP are university lecture notes. X1–X3 are tertiary but give explicit formulas and worked
numbers; fine for typical values and definitions, not for design decisions. Turbine map data for
production automotive turbos is effectively not public — that is the one gap to plan around.
