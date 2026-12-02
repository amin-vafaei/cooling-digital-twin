# Power Plant Engine Cooling Circuit – Dynamic Model, Digital Twin and ML Fault Detection

A dynamic simulation model of the radiator-cooled high-temperature (HT) cooling water circuit of an engine power plant, written in MATLAB/GNU Octave. It is used to study the circuit under different operating conditions and to detect radiator fouling early, using two methods: a physics-based **digital twin** and a simple **machine-learning** detector. A Simulink version is in progress.

**Author:** Amin Vafaei, Mechanical Engineering student, Metropolia University of Applied Sciences

---

## Key results

| Method | Fouling detected at radiator capacity loss of |
|---|---|
| Machine-learning detector (regression on healthy data) | **≈ 16 %** |
| Physics-based digital twin (online UA estimate) | **≈ 18 %** |
| Conventional high-temperature alarm | ≈ 40 % |

Both digital methods warn long before the conventional alarm, because the temperature controller hides the fouling by opening the valve wider until it runs out of margin. The ML model fits the healthy behaviour with R² = 0.98.

![Digital twin](figures/scenario3a_digital_twin.png)

![Machine learning](figures/scenario3b_machine_learning.png)

---

## The system

Engine power plants usually cool the engines' HT water with radiators: finned-tube air coolers with fans. A thermostatic three-way valve splits the water between the radiator and a bypass to keep the engine outlet temperature at its setpoint.

```
                  Q_eng (heat from combustion, depends on load)
                        |
       T_in       +-----v------+      T_e        +--------------+
  +-------------->|   ENGINE   |---------------->| THERMOSTATIC |
  |               +------------+                 | 3-WAY VALVE  |
  |                                     bypass   +--+--------+--+
  |                                     (1-phi)     |        | to radiator (phi)
  |                                                 |  +-----v--------+
  |   +------+        mixing point                  |  |   RADIATOR   |<== ambient air
  +---| PUMP |<----------(+)<-----------------------+  |   (fans)     |==> warm air
      +------+            ^                            +-----+--------+
                          |              T_rad               |
                          +----------------------------------+
```

## Model equations (lumped dynamic thermal model)

```
Engine node    : C_e   dT_e/dt   = Q_eng(load) - m cp (T_e - T_in)
Radiator node  : C_rad dT_rad/dt = m_rad cp (T_e - T_rad) - Q_rad
Radiator duty  : Q_rad = eps(NTU, C_r) C_min (T_e - T_amb)   (cross-flow, both fluids unmixed)
Mixing point   : T_in  = (1 - phi) T_e + phi T_rad
Valve actuator : tau_v dx/dt = x_cmd - x,   phi = phi_leak + (1 - phi_leak) x
PI controller  : x_cmd = Kp (e + I/Ti),     e = T_e - T_set
```

Representative parameters for one engine of about 2 MW (600 kW heat to HT water at full load) are used. They can be replaced with data from a specific engine or plant.

## Scenarios

1. **Load steps** (50 → 100 → 30 %): a wax-element thermostatic valve compared with a PI-controlled valve. The PI valve holds 91 °C exactly; the wax valve settles 1–2 K lower depending on load.
2. **Ambient temperature from −10 °C to +40 °C:** the valve opens from about 6 % to 22 % to hold the engine temperature.
3. **Radiator fouling during normal operation:** eight hours (time compressed) with load changing every 20 minutes, a daily ambient temperature cycle of 20–35 °C, and radiator UA falling gradually to 50 % of its clean value. Sensor noise is added to the "plant" signals.

## Fault detection methods

**Physics-based digital twin.** A healthy copy of the model runs alongside the plant with the same inputs. The radiator UA is also estimated online from the measured temperatures and valve position by inverting the ε-NTU relation, giving a radiator health index. A cleaning warning is given when the estimated UA stays below 85 % for 10 minutes.

**Machine learning.** A regression model is trained on the healthy period only. It learns how the valve opening normally depends on engine load and ambient temperature, and sets its own alarm limit at four standard deviations of the normal variation. A fault is flagged when the measured valve opening stays above the predicted one by more than this limit for 10 minutes.

## How to run

1. Download all files into one folder.
2. Open GNU Octave or MATLAB in that folder (no toolboxes needed).
3. Run `power_plant_cooling_twin`. The full run takes a few minutes and produces four figures and a summary.

| File | Purpose |
|---|---|
| `power_plant_cooling_twin.m` | Main script: parameters, scenarios, plots, summary |
| `simulate_circuit.m` | Runs one simulation from steady state |
| `circuit_ode.m` | Model equations |
| `effectiveness_crossflow.m` | ε-NTU relation of the radiator |
| `estimate_UA.m` | Physics-based radiator health estimate |
| `ml_features.m` | Inputs (features) of the regression model |
| `first_sustained.m` | Detects conditions that last a given time |
| `report_event.m` | Prints events in the summary |

## Simplifications and next steps

- Constant pump flow and fan speed; linear valve characteristic; pipe delays neglected.
- Time is compressed; the thermal dynamics (about a minute) are much faster than fouling, so the results are representative.
- **In progress:** Simulink implementation of the same model.
- Possible extensions: fan speed control, pump curve, LT circuit and charge air cooler, validation against measured plant data.
