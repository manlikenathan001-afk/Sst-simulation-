# Simulation of a Solid State Transformer (SST) and a Line Frequency Transformer (LFT)

Project: *Simulation-Based Performance Analysis of a Solid-State Transformer for Power Quality Improvement in Distribution Networks Under Varying Load Conditions*

This repository holds the Python simulation behind Chapters Three and Four of the project report. It compares a conventional 100 kVA, 11 kV/415 V transformer (LFT) with an SST on the same network, under eight tests.

## How to run

    pip install -r requirements.txt
    python run_all.py

It takes about half a minute. It writes `results/results.json` (all the numbers in Chapter Four) and the figures in `figures/`. The large waveform files (`results/*.npz`) are created when you run it and are not stored in the repository.

You can also run the parts separately: `python sim.py lft`, `python sim.py sst`, `python analysis.py`, `python plots.py`.

## Files

| File | What it does |
|---|---|
| `sim.py` | The two models (LFT and SST), the eight test cases and the time stepping |
| `analysis.py` | Measures rms voltage, THD, TDD, regulation, power factor and the disturbance response |
| `plots.py` | Draws the figures used in Chapter Four |
| `run_all.py` | Runs everything in order |
| `results/results.json` | The numerical results |
| `figures/` | Figures 4.1 to 4.3 |

## The eight tests (Table 3.3 of the report)

1. No load  2. Light load, 25 kVA  3. Normal load, 60 kVA  4. Heavy load, 100 kVA  5. Non linear load (40 kW diode rectifier and 30 kVA linear load)  6. Sudden load change, 25 to 100 kVA and back  7. Voltage sag, source at 0.7 per unit  8. Voltage swell, source at 1.2 per unit. The linear loads have a power factor of 0.85 lagging. The disturbances act from 1.0 s to 1.2 s. Steady readings are taken between 0.8 s and 1.0 s.

## The models

**Network.** 11 kV, 50 Hz source, 2 km feeder (0.5 ohm/km, 1.1 mH/km), 100 kVA transformer with 4% impedance (1% resistance). All values are referred to the 415 V side.

**LFT.** Series resistance and inductance of the transformer and feeder, with a 10 uF capacitor per phase at the load point. The magnetising branch is neglected.

**SST.**
- *Input stage and DAB converters:* an average value model (no switching). It draws a sinusoidal current in phase with the input voltage, with 97% efficiency, a current limit of 1.3 per unit and a 2 ms response time. A PI controller holds the 800 V DC link (10 mF).
- *Inverter:* a three phase, four wire PWM inverter at 10 kHz, with a 1 mH, 50 uF output filter, simulated with its switching. Control is an outer voltage loop (proportional plus resonant terms at 50 Hz and the 5th, 7th, 11th and 13th harmonics), an inner current loop and load current feed forward, updated at 20 kHz.

**Non linear load.** A six pulse diode rectifier represented by a DC side current of 71.4 A, switched between the phases by the diodes, with the current transitions smoothed (time constant 150 us).

## Limitations (please read)

- The rectifier and DAB stages are not simulated with switching. The SST input power factor (1.00) and its sinusoidal source current are therefore results of the assumed control and not of a detailed converter model.
- The DC link and the source are ideal, and the inverter has no dead time or measurement noise.
- The controller gains were chosen for a stable response and were not optimised.
- The results describe the behaviour of this model and should be confirmed with a more detailed model or hardware.
