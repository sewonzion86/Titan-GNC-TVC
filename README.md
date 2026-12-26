# Landing on Titan: guidance and thrust-vector control

[![tests](https://github.com/sewonzion86/Titan-GNC-TVC/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/Titan-GNC-TVC/actions/workflows/tests.yml)

A simulation of a 1.2-tonne lander coming down on Saturn's moon Titan, in six degrees of freedom. The flight software only sees noisy sensors. It steers by swivelling the engines, and it still lands when one of the four engines stops.

**[Fly the landing yourself, against this autopilot](https://sewonzion86.github.io/#titan)**

![The lander loses one engine 100 m above the ground and still touches down next to the target](figures/landing.gif)

*One engine stops 100 m above the ground. The lander touches down 0.7 m from the target. It is not drawn to scale.*

## Results

| Requirement | Limit | Normal landing | Engine out at 100 m | Worst of 200 random landings |
|---|---:|---:|---:|---:|
| Vertical speed at touchdown | 2 m/s | 1.0 m/s | 1.0 m/s | 1.0 m/s |
| Sideways speed at touchdown | 1 m/s | 0.04 m/s | 0.07 m/s | 0.37 m/s |
| Tilt at touchdown | 10° | 3.4° | 5.9° | 3.6° |
| Distance from the target | 5 m | 0.8 m | 0.7 m | 2.2 m |
| Error of the final position estimate | 5 m | 1.4 m | 1.4 m | 3.7 m |
| Largest gimbal angle, 90% of the 12° stop | 10.8° | 4.8° | 8.8° | 9.6° |
| Propellant left | at least 10 kg | 107 kg | 107 kg | 69 kg |

Two more requirements, ignition above 100 m and a run that ends on the ground, were also met every time. **All 200 random landings met all nine.** They change the wind (0.5 to 3 times), the air density (±10%), the mass and the engine performance (±3%), the thrust limit, the starting point and speed, the engine alignment and the sensor errors.

![Touchdown points, sideways speed and gimbal angle of 200 random landings](figures/monte_carlo.png)

![Altitude, speed, distance, tilt, throttle and gimbal angle with and without an engine failure](figures/flight_profile.png)

## What makes Titan difficult

Gravity is seven times weaker than on Earth, but the air is more than four times denser. The lander falls at only 29 m/s, and the air still pushes harder than the engines.

To move left, the lander leans left. The air then hits its side and pushes it right. Above about 21 m/s the air wins, and **steering works backwards**.

![Share of the side thrust that is left after the air pushes back, against descent speed](figures/steering_reversal.png)

My first controller did not know this. It started to steer as soon as the engines lit, and it failed all ten of its own stress cases. This is what changed:

| Change | Reason |
|---|---|
| Brake first and steer later | Steering is weak or reversed at high speed |
| Correct the sideways force for what the air takes away | Below 17 m/s steering works again, but with less force than asked for |
| Make the position loop six times slower than the attitude loop | The two were almost equally fast, and the lander swung from side to side |
| Limit the turn rate, and hold the gimbals for half a second at ignition | A sudden demand drove the gimbals to their stop while the thrust was still building up |
| Limit the angular acceleration, and allow less lean near the ground | This keeps gimbal travel and tilt free for the new trim angle after an engine failure |
| After an engine failure, feed the new trim angle forward and point the thrust line at the target, not the nose | The remaining thrust no longer passes through the centre of mass |
| Take a fifth of each position fix instead of all of it | A single fix is only good to 3 m |

| | First controller | This controller |
|---|---:|---:|
| Stress cases passed | 0 of 10 | 10 of 10 |
| Random landings that met all nine requirements | 0 of 200 | 200 of 200 |
| Distance from the target with an engine out at 100 m | 16.0 m | 0.7 m |
| Distance from the target when starting 180 m to the side | 33.1 m | 0.7 m |
| Propellant used in the normal landing | 29.5 kg | 42.6 kg |

The price is 13 kg more propellant, because the lander brakes earlier and comes down more slowly.

## How it works

```mermaid
flowchart LR
    S[Gyro, accelerometer, radar,<br>Doppler, position fixes] --> N[Navigate<br>dead reckoning and<br>fixed-gain corrections]
    N --> G[Guide<br>ZEM/ZEV law downwards,<br>speed profile sideways]
    G --> C[Steer<br>attitude error, turn rate,<br>gimbal angles]
    C --> V[Lander model<br>17 states, RK4 at 100 Hz]
    V --> S
```

1. **Free fall.** The engines stay off until the height needed for braking is reached, about 740 m.
2. **Braking.** Straight down from 29 m/s towards 14 m/s at 350 m.
3. **Steering.** The lander moves sideways as soon as at least 35% of the side thrust gets through.
4. **Final descent.** From 15 m it eases to a steady 1 m/s.

The three functions `navigate`, `guide` and `steer` in the code follow the diagram.

## Checks

- **Two languages, one result.** Without sensor noise, the Python and MATLAB versions agree to nine decimals, with and without an engine failure. With its own random noise, the MATLAB version passes all ten stress cases too (run in GNU Octave 8.4).
- **Physics.** The pressure at the ground equals the weight of the air above it, and the propellant used matches the thrust history.
- **Time step.** Half the time step gives the same landing.
- **Every engine, any height.** In 100 more landings one of the four engines stopped somewhere between 600 m and 15 m. All of them met all nine requirements. The largest gimbal angle was 10.6°, and the largest tilt at touchdown was 9.7°.

`python/test_titan.py` runs on every push.

## Run it

```bash
pip install -r requirements.txt
cd python
python titan_gnc_tvc.py                     # normal landing and plots
python titan_gnc_tvc.py --cases             # ten stress cases
python titan_gnc_tvc.py --mc 200            # 200 random landings, about 8 minutes on two cores
python titan_gnc_tvc.py --engine-out 100    # one engine stops at a random height
python -m pytest -q                         # checks
```

In MATLAB or GNU Octave, from the `matlab` folder:

```matlab
Titan_GNC_TVC;                                            % normal landing and plots
Titan_GNC_TVC(false, 12, struct('windScale', 3));         % other seed, three times the wind
Titan_Verify_MC(0);                                       % ten stress cases
```

## What is in this repository

| Path | Content |
|---|---|
| `python/titan_gnc_tvc.py` | Lander model, sensors, flight software and batch runs, in one file |
| `python/test_titan.py` | Checks |
| `python/make_figures.py` | Figures and animation |
| `matlab/Titan_GNC_TVC.m` | The same model in MATLAB |
| `matlab/Titan_Verify_MC.m` | Stress cases and random landings in MATLAB |
| `results/` | Data of the stress cases, the 200 random landings and 100 engine failures |

## Limits

- The vehicle is invented. Mass, engines and aerodynamic coefficients are assumptions.
- The engines are assumed to throttle down to 7.5% of their maximum, which few real engines can do. The lander never needed more than about a third of the maximum, so smaller engines would suit it better.
- The ground is flat. Propellant slosh, bending and the effect of the exhaust near the ground are left out.
- The attitude comes from the gyro alone, and the filter gains are fixed. A Kalman filter is the next step.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
